"""One gene's ClinVar records against the HPRC r2 D_ST / recurrence layer, bin by bin.

Juan, 2026-09-12: "let's explore SORD more. P/LP variants are there? and how many are in ancestry differentiated
intervals?" -- answered for any gene by name, from the same sources the ClinVar network was built from.

Per 1 kb GRCh38 bin of the gene body (GENCODE v37 gene footprint, introns included):
  cohort recurrence (464 lattice haplotypes): n_assemblies, n_nonsimple, dominant motif, recurrence class
  D_ST arm (456 haplotypes, autosomes): n_hap, n_hap_distorted, presence D_ST on is_distorted, permutation q
  per-pCLAI-cluster k/n (distorted / scored), the bin annotation (gene part, RM class, GIAB flags), exon numbers
  status from the two thresholds -- differentiated = q < 0.05 AND n_nonsimple >= 24 (the network's `both` view);
     q_only (q < 0.05, fewer than 24); recurrent (>= 24, q not < 0.05 or unscored); rare (1-23, not q);
     clean (no non-simple haplotype)
  ClinVar records on the bin by tier (PLP / VUS / Conflicting / Other / Benign)
Per ClinVar record: every record ClinVar assigns to the gene (GENEINFO) or that lies inside the GENCODE body --
  position, alleles, class, stars, review status, condition, molecular consequence, rs, exon, in_gene_body, and the
  record's bin with its status and numbers.
Clusters are named by pCLAI centroid; no ancestry label is assigned.

EMITS <net>/genes/<GENE>.bins.tsv  <net>/genes/<GENE>.records.tsv   and prints the totals
Usage: gene_clinvar_lookup.py <GENE_NAME>
"""
import os
import re
import sys

import polars as pl

from gossamer import features as F

GENE = sys.argv[1]
BIN = 1000
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
ANA = f"{D}/analysis"
NET = f"{ANA}/clinvar/network"
OUT = f"{NET}/genes"
CLIN = f"{ANA}/clinvar/clinvar.20260905.dst.parquet"
REC = f"{D}/cohort_recurrence.parquet"
DD = f"{ANA}/cohort.dst_is_distorted.parquet"
QP = f"{ANA}/null/presence/cohort.dst_null.is_distorted.parquet"
PCT = f"{ANA}/cohort.pct_by_cluster.parquet"
ANN = "/scratch/twlab/Juan/GOSSAMER_Data/refs/GRCh38_bin_annotations.1kb.parquet"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
VIEW_VARIANTS = f"{NET}/views/both/variants.tsv"
LABELS = ["c-1.743_0.207", "c0.445_-1.314", "c0.477_-0.507", "c0.695_0.907"]
Q_MAX, FLOOR = 0.05, 24
KEY = ["contig", "bin_start"]
os.makedirs(OUT, exist_ok=True)


def cols_present(path, wanted):
    have = pl.scan_parquet(path).collect_schema().names()
    return [c for c in wanted if c in have]


def tier_expr():
    return (pl.when(pl.col("sig_class").is_in(["P", "LP", "P/LP"])).then(pl.lit("PLP"))
              .when(pl.col("sig_class") == "VUS").then(pl.lit("VUS"))
              .when(pl.col("sig_class") == "Conflicting").then(pl.lit("Conflicting"))
              .when(pl.col("sig_class").is_in(["B", "LB", "B/LB"])).then(pl.lit("Benign"))
              .otherwise(pl.lit("Other")).alias("tier"))


# ---------------------------------------------------------------- gene footprint and exons
genes = F.read_gtf(GTF, feature="gene", group_by="gene_id", keep_attrs=("gene_name", "gene_type"))
g = genes.filter(pl.col("gene_name") == GENE)
assert g.height >= 1, f"{GENE}: not in {GTF}"
if g.height > 1:
    print(f"NOTE {GENE} has {g.height} gene rows (PAR or duplicate symbol); all are used", flush=True)
CONTIG = g["chrom"][0]
G_START, G_END = int(g["start"].min()), int(g["end"].max())
print(f"{GENE}: {CONTIG}:{G_START:,}-{G_END:,} ({G_END - G_START:,} bp, {g['strand'][0]} strand, {g['gene_type'][0]}, {g['feature_id'][0]})", flush=True)

ex = (F.read_gtf(GTF, feature="exon", group_by="transcript_id", keep_attrs=("gene_name", "gene_id"))
        .filter(pl.col("gene_name") == GENE).rename({"feature_id": "transcript_id"}))
# GENCODE exon_number counts from the 5' end: ascending by start on +, descending on -
ex = ex.with_columns(pl.when(pl.col("strand") == "+").then(pl.col("start").rank("ordinal").over("transcript_id"))
                       .otherwise((-pl.col("start")).rank("ordinal").over("transcript_id")).cast(pl.Int64).alias("exon_number"))
print(f"  exons: {ex.height} rows over {ex['transcript_id'].n_unique()} basic transcripts", flush=True)

bins = pl.DataFrame({"contig": CONTIG, "bin_start": list(range(G_START // BIN * BIN, (G_END - 1) // BIN * BIN + BIN, BIN))}).with_columns(
    pl.col("bin_start").cast(pl.Int64), (pl.col("bin_start") + BIN).alias("bin_end"))
# exon overlap per bin: distinct exon numbers (over transcripts) touching the bin
exb = (bins.join(ex.select("start", "end", "transcript_id", "exon_number"), how="cross")
           .filter((pl.col("start") < pl.col("bin_end")) & (pl.col("end") > pl.col("bin_start")))
           .group_by(KEY).agg(pl.col("exon_number").unique().sort().cast(pl.Utf8).str.join(",").alias("exons"),
                              pl.col("transcript_id").n_unique().alias("n_transcripts_with_exon")))
bins = bins.join(exb, on=KEY, how="left")

# ---------------------------------------------------------------- per-bin sources, filtered to the gene while scanning
def scan(path, cols, key=("contig", "start")):
    """Rows of one bin table on the gene's bins; `key` names that table's (contig, bin start) columns
    (the cohort tables use (contig, start); the annotation table is keyed on (chrom, bin_start))."""
    c, s = key
    lo, hi = int(bins["bin_start"].min()), int(bins["bin_start"].max())
    return (pl.scan_parquet(path).select(cols_present(path, list(key) + [x for x in cols if x not in key]))
              .filter((pl.col(c) == CONTIG) & (pl.col(s) >= lo) & (pl.col(s) <= hi))
              .collect().rename({c: "contig", s: "bin_start"}))

rec = scan(REC, ["contig", "start", "n_assemblies", "n_simple", "n_attraction", "n_compression", "n_depletion", "n_moderate",
                 "breadth", "dominant_motif", "recurrence_class"]).with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple"))
dd = scan(DD, ["contig", "start", "n_hap", "frac_hap_distorted", "dst_presence", "invariance_presence"]).rename(
    {"dst_presence": "dst_presence.is_distorted", "invariance_presence": "invariance.is_distorted"})
dd = dd.with_columns((pl.col("frac_hap_distorted") * pl.col("n_hap")).round(0).cast(pl.Int64).alias("n_hap_distorted"))
qp = scan(QP, ["contig", "start", "q_bh", "p_perm", "p", "n_perm"])
qp = qp.rename({"q_bh": "q_presence.is_distorted", **{c: f"{c}_presence" for c in ("p_perm", "p", "n_perm") if c in qp.columns}})
kn = scan(PCT, ["contig", "start", "label", "n_hap", "n_distorted"]).filter(pl.col("label").is_in(LABELS))
kd = kn.pivot(values="n_distorted", index=KEY, on="label", aggregate_function="first").rename({l: f"k.{l}" for l in LABELS if l in kn["label"].unique()})
kh = kn.pivot(values="n_hap", index=KEY, on="label", aggregate_function="first").rename({l: f"n.{l}" for l in LABELS if l in kn["label"].unique()})
for l in LABELS:   # a cluster below min-group at every bin of a small gene would be absent from the pivot
    for t, pre in ((kd, "k"), (kh, "n")):
        if f"{pre}.{l}" not in t.columns:
            t.insert_column(t.width, pl.lit(None, dtype=pl.Int64).alias(f"{pre}.{l}"))
kn = kd.join(kh, on=KEY, how="inner")
ann_cols = pl.scan_parquet(ANN).collect_schema().names()
ann_want = [c for c in ["gene_part", "gene_part_bt", "RM_class", "RM_subfamily", "smaht_tier", "in_PLS", "in_pELS", "in_dELS", "in_CpG_island"] if c in ann_cols]
ann_want += [c for c in ann_cols if c.startswith("in_GIAB_") and re.search(r"segdups$|lowmappabilityall|alldifficult|collapsed", c)]
ann = scan(ANN, ann_want, key=("chrom", "bin_start"))
for t in (rec, dd, qp, kn, ann):
    assert t.group_by(KEY).len().filter(pl.col("len") > 1).height == 0
    bins = bins.join(t, on=KEY, how="left")

KCOL, NCOL = [f"k.{l}" for l in LABELS], [f"n.{l}" for l in LABELS]
bins = bins.with_columns(
    pl.col("n_nonsimple").fill_null(0),
    (pl.col("q_presence.is_distorted") < Q_MAX).fill_null(False).alias("passes_q"),
    (pl.col("n_nonsimple").fill_null(0) >= FLOOR).alias("passes_floor"),
    *[(pl.col(k) / pl.col(n)).alias(f"pct.{l}") for k, n, l in zip(KCOL, NCOL, LABELS)],
    pl.concat_str([pl.concat_str([pl.lit(l + "="), pl.col(k).cast(pl.Utf8), pl.lit("/"), pl.col(n).cast(pl.Utf8)]) for l, k, n in zip(LABELS, KCOL, NCOL)],
                  separator=" ", ignore_nulls=True).alias("cluster_counts"))
bins = bins.with_columns(
    pl.when(pl.col("passes_q") & pl.col("passes_floor")).then(pl.lit("differentiated"))
      .when(pl.col("passes_q")).then(pl.lit("q_only"))
      .when(pl.col("passes_floor")).then(pl.lit("recurrent"))
      .when(pl.col("n_nonsimple") > 0).then(pl.lit("rare"))
      .otherwise(pl.lit("clean")).alias("status"))
# the per-cluster k must sum to the D_ST arm's distorted count wherever both exist
tie = bins.filter(pl.col(KCOL[0]).is_not_null() & pl.col("n_hap_distorted").is_not_null()).filter(pl.sum_horizontal(KCOL) != pl.col("n_hap_distorted")).height
assert tie == 0, f"{tie} bins where per-cluster k does not sum to n_hap_distorted"

# ---------------------------------------------------------------- ClinVar records: assigned to the gene by ClinVar, or inside the body
vcols = ["contig", "pos", "start", "variation_id", "ref", "alt", "sig_class", "stars", "clnrevstat", "clndn", "gene_symbol", "geneinfo", "clnvc", "mc", "rs", "origin"]
pat = rf"(^|\|){re.escape(GENE)}:"
v = (pl.scan_parquet(CLIN).select(cols_present(CLIN, vcols))
       .filter((pl.col("contig") == CONTIG) & ((pl.col("geneinfo").str.contains(pat)) | ((pl.col("pos") > G_START) & (pl.col("pos") <= G_END))))
       .collect().rename({"start": "bin_start"}))
v = v.with_columns(tier_expr(), pl.col("geneinfo").str.contains(pat).alias("clinvar_assigns_to_gene"),
                   ((pl.col("pos") > G_START) & (pl.col("pos") <= G_END)).alias("in_gene_body"),
                   pl.col("pos").cast(pl.Int64), pl.col("bin_start").cast(pl.Int64))
# bin of the record as the network computed it must be the 0-based bin of pos
mis = v.filter(((pl.col("pos") - 1) // BIN * BIN) != pl.col("bin_start")).height
assert mis == 0, f"{mis} records whose stored bin is not (pos-1)//{BIN}"
# exon of the record (distinct exon numbers over transcripts containing pos)
exv = (v.select("variation_id", "pos").join(ex.select("start", "end", "exon_number"), how="cross")
         .filter((pl.col("pos") > pl.col("start")) & (pl.col("pos") <= pl.col("end")))
         .group_by("variation_id").agg(pl.col("exon_number").unique().sort().cast(pl.Utf8).str.join(",").alias("exon")))
v = v.join(exv, on="variation_id", how="left")
bin_side = ["bin_end", "status", "passes_q", "passes_floor", "n_assemblies", "n_nonsimple", "dominant_motif", "recurrence_class",
            "n_hap", "n_hap_distorted", "frac_hap_distorted", "dst_presence.is_distorted", "q_presence.is_distorted", "cluster_counts"] + KCOL + NCOL + ann_want
v = v.join(bins.select(KEY + bin_side), on=KEY, how="left")
# records outside the footprint bins (assigned by ClinVar but upstream/downstream) get their status from the sources directly
outside = v.filter(pl.col("status").is_null())
if outside.height:
    print(f"NOTE {outside.height} records assigned to {GENE} by ClinVar lie outside the GENCODE footprint bins ({outside['pos'].min():,}-{outside['pos'].max():,}); "
          f"their bin status is left null", flush=True)
v = v.sort("pos")

# ---------------------------------------------------------------- consistency with the network's both view
if os.path.exists(VIEW_VARIANTS) or os.path.exists(VIEW_VARIANTS + ".gz"):
    p = VIEW_VARIANTS if os.path.exists(VIEW_VARIANTS) else VIEW_VARIANTS + ".gz"
    vb = pl.read_csv(p, separator="\t", infer_schema_length=10000, schema_overrides={"contig": pl.Utf8, "variation_id": pl.Utf8, "rec_id": pl.Utf8, "rs": pl.Utf8})
    vb = vb.filter(pl.col("gene_names").fill_null("").str.split(",").list.contains(GENE))
    mine = v.filter(pl.col("in_gene_body") & (pl.col("status") == "differentiated") & (pl.col("tier") != "Benign"))
    a, b = set(vb["variation_id"].cast(pl.Utf8)), set(mine["variation_id"].cast(pl.Utf8))
    print(f"network both view: {vb.height} non-benign records in {GENE} body on differentiated bins ({(vb['tier'] == 'PLP').sum()} PLP); "
          f"recomputed here: {mine.height} ({(mine['tier'] == 'PLP').sum()} PLP); identical sets: {a == b}", flush=True)
    assert a == b, (sorted(a - b)[:10], sorted(b - a)[:10])

# ---------------------------------------------------------------- write + report
bins = bins.join(v.filter(pl.col("in_gene_body")).group_by(KEY).agg(
    pl.len().alias("n_records"), *[(pl.col("tier") == t).sum().alias(f"n_{t}") for t in ("PLP", "VUS", "Conflicting", "Other", "Benign")],
    pl.col("variation_id").filter(pl.col("tier") == "PLP").cast(pl.Utf8).sort().str.join(",").alias("plp_variation_ids")), on=KEY, how="left")
bins = bins.with_columns([pl.col(c).fill_null(0) for c in ["n_records", "n_PLP", "n_VUS", "n_Conflicting", "n_Other", "n_Benign"]]).sort("bin_start")
bins.write_csv(f"{OUT}/{GENE}.bins.tsv", separator="\t")
v.write_csv(f"{OUT}/{GENE}.records.tsv", separator="\t")

with pl.Config(tbl_rows=200, tbl_width_chars=300, fmt_str_lengths=60, tbl_cols=30):
    print(f"\n=== {GENE} bins: {bins.height} x 1 kb, by status ===")
    print(bins.group_by("status").agg(pl.len().alias("bins"), pl.col("n_records").sum(), pl.col("n_PLP").sum(), pl.col("n_nonsimple").min().alias("nonsimple_min"),
                                     pl.col("n_nonsimple").max().alias("nonsimple_max")).sort("bins", descending=True))
    print(f"\n=== {GENE} bin profile ===")
    print(bins.select("bin_start", "exons", "gene_part_bt" if "gene_part_bt" in bins.columns else "gene_part", *[c for c in ann_want if c.startswith("in_GIAB_")][:3],
                      "n_nonsimple", "dominant_motif", "n_hap_distorted", "n_hap", "dst_presence.is_distorted", "q_presence.is_distorted", "status", "cluster_counts", "n_records", "n_PLP"))
    print(f"\n=== {GENE} ClinVar records: {v.height} (ClinVar-assigned {v['clinvar_assigns_to_gene'].sum()}, in GENCODE body {v['in_gene_body'].sum()}) ===")
    print(v.group_by("tier", "status").len().sort("tier", "status"))
    print(v.filter(pl.col("in_gene_body")).group_by("tier").agg(pl.len().alias("in_body"), (pl.col("status") == "differentiated").sum().alias("on_differentiated_bins"),
                                                              (pl.col("status") == "q_only").sum().alias("on_q_only"), (pl.col("status") == "recurrent").sum().alias("on_recurrent"),
                                                              (pl.col("status") == "rare").sum().alias("on_rare"), (pl.col("status") == "clean").sum().alias("on_clean")).sort("tier"))
    print(f"\n=== {GENE} P/LP records ===")
    print(v.filter(pl.col("tier") == "PLP").select("pos", "ref", "alt", "sig_class", "stars", "clnrevstat", "clndn", "mc", "rs", "exon", "in_gene_body", "bin_start", "status",
                                                    "n_nonsimple", "n_hap_distorted", "n_hap", "q_presence.is_distorted", "cluster_counts"))
print(f"\n-> {OUT}/{GENE}.bins.tsv\n-> {OUT}/{GENE}.records.tsv")
