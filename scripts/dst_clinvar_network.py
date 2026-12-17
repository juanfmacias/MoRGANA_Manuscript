"""Interval -> ClinVar variant -> feature (gene / cCRE) -> gene -> OMIM network over the distorted GRCh38 bins.

Juan, 2026-09-12: "how many variants in ClinVar that are non-benign are in distorted regions? of those in
distorted regions how many are in cCREs or genes? of those in genes how many of those genes are OMIM genes?
of cCREs how many are within regulatory distance (different distance threshold for PLS than for pELS and
dELS)? ... an interval to variant to feature to gene to OMIM network. Each of those intervals has a Dst and
recurrence rate. Once we have that, then we can look for interesting patterns."

NODES AND EDGES (all GRCh38, 1 kb bins; point-in-interval joins are exact on the variant position):
  intervals   every 1 kb bin where at least one of the 464 lattice haplotypes carries a non-simple motif
              (frac_nonsimple > 0), with the cohort recurrence (breadth, recurrence_class, dominant motif,
              donor recurrence), the D_ST arm's per-bin values (456 haplotypes: frac_hap_distorted,
              dst_presence.is_distorted, dst_value / dst_presence of source leakage, their BH q, invariance)
              and the per-pCLAI-cluster %distorted; adjacent intervals are merged into region_id.
  variants    ClinVar (release 2026-09-05) records whose class is NOT benign (B / LB / B/LB), on those bins.
              tier = PLP (P, LP, P/LP) | VUS | Conflicting | Other (Other + Not provided).
  variant->gene   variant inside a GENCODE v37 basic gene body (any gene_type; the type is carried).
  variant->cCRE   variant inside an ENCODE SCREEN cCRE (PLS / pELS / dELS).
  cCRE->gene      a gene whose transcript TSS (GENCODE v37 basic) lies within the class-specific regulatory
                  distance of the element: --pls-dist for PLS (default 2,000 bp), --els-dist for pELS and dELS
                  (default 50,000 bp); every gene within the window is linked, with the distance to its nearest
                  TSS and a flag for the nearest gene overall. The nearest-TSS distance DISTRIBUTION per class
                  is emitted separately so the thresholds can be derived rather than chosen.
  gene->OMIM      OMIM genemap2 by Ensembl gene id: morbid_strict (mapping key 3, no {} [] ?), any_phenotype,
                  MIM numbers, inheritance, phenotype strings.
Genes and cCREs also carry their own per-element D_ST (bp-weighted mean over the element's bins, from
cohort.dst.genes / cohort.dst.ccre).

The funnel table counts variants -> in gene -> genes -> OMIM genes, and variants -> in cCRE (by class) ->
cCREs linked to a gene -> linked genes -> OMIM, for every tier and for several definitions of "distorted
region" (frac_nonsimple thresholds, breadth >= recurrence_hi, each recurrence_class), plus the genome-wide
denominators. Bin-level throughout: a variant "in a distorted interval" says the bin's read placement is
distorted / ancestry-structured across the cohort, nothing about the variant call itself.

EMITS <out>/net_intervals.tsv, net_regions.tsv, net_variants.tsv, net_variant_gene.tsv, net_variant_ccre.tsv,
      net_ccre_gene.tsv, net_gene_omim.tsv, net_ccre_tss_distance.tsv, net_funnel.tsv, net_params.json
Usage: dst_clinvar_network.py [--pls-dist 2000] [--els-dist 50000] [--max-scan 200000]
"""
import json
import os
import sys

import polars as pl

from agg_helpers import modal, n_runs

from gossamer import features as F

BIN = 1000
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
ANA = f"{D}/analysis"
OUT = f"{ANA}/clinvar/network"
CLIN = f"{ANA}/clinvar/clinvar.20260905.dst.parquet"
REC = f"{D}/cohort_recurrence.parquet"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
OMIM = "/scratch/twlab/Juan/GOSSAMER_Data/refs/omim_genemap2_parsed.tsv"
KEY = ["contig", "bin_start"]
LABELS = ["c-1.743_0.207", "c0.445_-1.314", "c0.477_-0.507", "c0.695_0.907"]


def arg(name, default):
    return type(default)(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


PLS_DIST, ELS_DIST, MAX_SCAN = arg("--pls-dist", 2000), arg("--els-dist", 50000), arg("--max-scan", 200000)
os.makedirs(OUT, exist_ok=True)


def bins_of(df, idcol, start="start", end="end"):
    """(idcol, contig, bin_start) for every bin a 0-based half-open interval touches."""
    return (df.filter(pl.col(end) > pl.col(start))
              .with_columns(pl.int_ranges(pl.col(start) // BIN, (pl.col(end) - 1) // BIN + 1).alias("_b"))
              .explode("_b").select(pl.col(idcol), pl.col("contig"), (pl.col("_b") * BIN).alias("bin_start")))


def cols_present(path, wanted):
    have = pl.scan_parquet(path).collect_schema().names()
    return [c for c in wanted if c in have]


# ---------------------------------------------------------------- 1. intervals
rec = (pl.read_parquet(REC, columns=["contig", "start", "n_assemblies", "n_donors", "n_distorted", "n_donors_distorted",
                                     "donor_recurrence", "n_attraction", "n_compression", "n_depletion", "n_moderate", "n_simple",
                                     "breadth", "class_concordance", "dominant_motif", "dominant_recurrence", "recurrence_class"])
         .rename({"start": "bin_start"})
         .with_columns(((pl.col("n_assemblies") - pl.col("n_simple")) / pl.col("n_assemblies")).alias("frac_nonsimple")))
n_bins_all = rec.height
uni = rec.filter(pl.col("n_simple") < pl.col("n_assemblies")).sort(KEY)
print(f"cohort recurrence: {n_bins_all:,} bins; universe (>= 1 non-simple haplotype): {uni.height:,} bins; "
      f"breadth > 0 on {(uni['breadth'] > 0).sum():,}; classes {dict(uni.group_by('recurrence_class').len().iter_rows())}", flush=True)

dd = pl.read_parquet(f"{ANA}/cohort.dst_is_distorted.parquet",
                     columns=cols_present(f"{ANA}/cohort.dst_is_distorted.parquet", ["contig", "start", "n_hap", "frac_hap_distorted", "dst_presence", "invariance_presence"]))
dd = dd.rename({"start": "bin_start", "dst_presence": "dst_presence.is_distorted", "invariance_presence": "invariance.is_distorted"})
dl = pl.read_parquet(f"{ANA}/cohort.dst_ref_align_source_leakage.parquet", columns=["contig", "start", "dst_value", "dst_presence"])
dl = dl.rename({"start": "bin_start", "dst_value": "dst_value.leakage", "dst_presence": "dst_presence.leakage"})
qs = []
for path, name in ((f"{ANA}/null/presence/cohort.dst_null.is_distorted.parquet", "q_presence.is_distorted"),
                   (f"{ANA}/null/presence/cohort.dst_null.ref_align_source_leakage.parquet", "q_presence.leakage"),
                   (f"{ANA}/null/cohort.dst_null.ref_align_source_leakage.parquet", "q_value.leakage")):
    if os.path.exists(path):
        qs.append(pl.read_parquet(path, columns=["contig", "start", "q_bh"]).rename({"start": "bin_start", "q_bh": name}))
pct = pl.read_parquet(f"{ANA}/cohort.pct_by_cluster.parquet", columns=["contig", "start", "label", "pct_distorted"])
pctw = (pct.pivot(values="pct_distorted", index=["contig", "start"], on="label", aggregate_function="first")
           .rename({"start": "bin_start", **{l: f"pct_distorted.{l}" for l in LABELS}}))
for t in [dd, dl] + qs + [pctw]:
    assert t.group_by(KEY).len().filter(pl.col("len") > 1).height == 0
    uni = uni.join(t, on=KEY, how="left")
# region_id: adjacent universe bins on the same contig
uni = uni.sort(KEY).with_columns(
    ((pl.col("contig") != pl.col("contig").shift(1)) | (pl.col("bin_start") != pl.col("bin_start").shift(1) + BIN)).fill_null(True).alias("_new"))
uni = uni.with_columns(pl.col("_new").cum_sum().alias("region_id")).drop("_new")
uni = uni.with_columns((pl.col("bin_start") + BIN).alias("bin_end"))
print(f"regions: {uni['region_id'].n_unique():,}", flush=True)

# ---------------------------------------------------------------- 2. variants (non-benign ClinVar on universe bins)
vcols = ["contig", "pos", "start", "variation_id", "ref", "alt", "sig_class", "stars", "clnrevstat", "clndn", "gene_symbol",
         "geneinfo", "clnvc", "mc", "rs"]
v = pl.read_parquet(CLIN, columns=cols_present(CLIN, vcols)).rename({"start": "bin_start"})
n_clinvar_all = v.height
v = v.filter(~pl.col("sig_class").is_in(["B", "LB", "B/LB"]))
v = v.with_columns(pl.when(pl.col("sig_class").is_in(["P", "LP", "P/LP"])).then(pl.lit("PLP"))
                     .when(pl.col("sig_class") == "VUS").then(pl.lit("VUS"))
                     .when(pl.col("sig_class") == "Conflicting").then(pl.lit("Conflicting"))
                     .otherwise(pl.lit("Other")).alias("tier"))
n_nonbenign_all = v.height
tier_all = dict(v.group_by("tier").len().iter_rows())
if v["variation_id"].n_unique() != v.height:  # ClinVar VariationIDs are one per record, but never assume
    v = v.with_row_index("rec_id")
else:
    v = v.with_columns(pl.col("variation_id").alias("rec_id"))
v = v.join(uni.select(KEY + ["region_id", "recurrence_class", "breadth", "frac_nonsimple", "dominant_motif", "frac_hap_distorted",
                             "dst_presence.is_distorted", "q_presence.is_distorted", "dst_value.leakage", "q_value.leakage"]), on=KEY, how="inner")
print(f"ClinVar: {n_clinvar_all:,} records; non-benign {n_nonbenign_all:,} ({tier_all}); on universe bins {v.height:,} "
      f"({dict(v.group_by('tier').len().iter_rows())})", flush=True)

# ---------------------------------------------------------------- 3. genes, TSSs, cCREs, OMIM
genes = (F.read_gtf(GTF, feature="gene", group_by="gene_id", keep_attrs=("gene_name", "gene_type"))
           .rename({"feature_id": "gene_id", "chrom": "contig"}).select("gene_id", "gene_name", "gene_type", "contig", "start", "end", "strand"))
tx = (F.read_gtf(GTF, feature="transcript", group_by="transcript_id", keep_attrs=("gene_id", "gene_name", "gene_type"))
        .rename({"feature_id": "transcript_id", "chrom": "contig"}))
tss = (tx.with_columns(pl.when(pl.col("strand") == "+").then(pl.col("start")).otherwise(pl.col("end") - 1).alias("tss"))
         .select("contig", "tss", "gene_id", "gene_name", "gene_type", "transcript_id").unique(subset=["contig", "tss", "gene_id"]))
cc = pl.concat([pl.read_csv(f"{CCRE}/Sorted.ENCODE_CCRE_{c}.bed.gz", separator="\t", has_header=False, infer_schema_length=0)
                  .select(pl.col("column_1").alias("contig"), pl.col("column_2").cast(pl.Int64).alias("start"), pl.col("column_3").cast(pl.Int64).alias("end"),
                          pl.col("column_4").alias("ccre_id"), pl.lit(c).alias("ccre_class")) for c in ("PLS", "pELS", "dELS")])
assert cc["ccre_id"].n_unique() == cc.height, "cCRE accessions not unique across classes"
omim = pl.read_csv(OMIM, separator="\t", infer_schema_length=0)
# sorted + maintain_order because omim_mim_numbers / omim_inheritance / omim_phenotypes are ROW-ALIGNED lists:
# sorting them independently would break the correspondence between a MIM number and its inheritance, so the
# determinism has to come from a fixed input order, not from sorting each list.
omim_e = (omim.filter(pl.col("ensembl_id") != "").sort(["ensembl_id", "mim_number"])
              .group_by("ensembl_id", maintain_order=True).agg(pl.col("mim_number").str.join("|").alias("omim_mim_numbers"), pl.col("approved_symbol").first().alias("omim_symbol"),
                                          (pl.col("morbid_strict") == "true").any().alias("omim_morbid_strict"),
                                          (pl.col("any_phenotype") == "true").any().alias("omim_any_phenotype"),
                                          pl.col("inheritance").str.join("|").alias("omim_inheritance"), pl.col("phenotypes").str.join(" ;; ").alias("omim_phenotypes")))
genes = genes.with_columns(pl.col("gene_id").str.replace(r"\.\d+$", "").alias("_ensg")).join(omim_e, left_on="_ensg", right_on="ensembl_id", how="left").drop("_ensg")
genes = genes.with_columns(pl.col("omim_morbid_strict").fill_null(False), pl.col("omim_any_phenotype").fill_null(False))
gd_path, cd_path = f"{ANA}/cohort.dst.genes.parquet", f"{ANA}/cohort.dst.ccre.parquet"
GM = ["dst_presence.is_distorted__bpmean", "dst_value.ref_align_source_leakage__bpmean", "dst_presence.ref_align_source_leakage__bpmean", "n_bins_total"]
gdst = pl.read_parquet(gd_path, columns=cols_present(gd_path, ["gene_id"] + GM)).rename({c: f"gene_{c}" for c in GM if c in cols_present(gd_path, GM)})
cdst = pl.read_parquet(cd_path, columns=cols_present(cd_path, ["feature_id"] + GM)).rename({"feature_id": "ccre_id", **{c: f"ccre_{c}" for c in GM if c in cols_present(cd_path, GM)}})
assert gdst["gene_id"].n_unique() == gdst.height and cdst["ccre_id"].n_unique() == cdst.height
genes = genes.join(gdst, on="gene_id", how="left")
print(f"genes {genes.height:,} (OMIM morbid_strict {genes['omim_morbid_strict'].sum():,}); TSSs {tss.height:,}; cCREs {cc.height:,}", flush=True)

# ---------------------------------------------------------------- 4. edges
vpos = v.select("rec_id", "contig", "bin_start", "pos", "tier").with_columns((pl.col("pos") - 1).alias("p0"))
vg = (vpos.join(bins_of(genes, "gene_id"), on=KEY, how="inner").join(genes.select("gene_id", "start", "end"), on="gene_id")
          .filter((pl.col("p0") >= pl.col("start")) & (pl.col("p0") < pl.col("end")))
          .select("rec_id", "gene_id").unique()
          .join(genes.drop(["start", "end", "contig"]), on="gene_id", how="left"))
vc = (vpos.join(bins_of(cc, "ccre_id"), on=KEY, how="inner").join(cc.select("ccre_id", "start", "end"), on="ccre_id")
          .filter((pl.col("p0") >= pl.col("start")) & (pl.col("p0") < pl.col("end")))
          .select("rec_id", "ccre_id").unique()
          .join(cc.rename({"start": "ccre_start", "end": "ccre_end"}).drop("contig"), on="ccre_id", how="left").join(cdst, on="ccre_id", how="left"))
vg = vg.join(v.select("rec_id", "tier"), on="rec_id", how="left")   # tier rides on every edge (job 47094203 died without it)
vc = vc.join(v.select("rec_id", "tier"), on="rec_id", how="left")
print(f"edges: variant->gene {vg.height:,} ({vg['rec_id'].n_unique():,} variants, {vg['gene_id'].n_unique():,} genes); "
      f"variant->cCRE {vc.height:,} ({vc['rec_id'].n_unique():,} variants, {vc['ccre_id'].n_unique():,} cCREs)", flush=True)

# cCRE -> gene by TSS distance; scan a wide window once, keep the distribution, then apply the class thresholds
hit = cc.filter(pl.col("ccre_id").is_in(vc["ccre_id"].unique()))
win = hit.with_columns((pl.col("start") - MAX_SCAN).clip(lower_bound=0).alias("ws"), (pl.col("end") + MAX_SCAN).alias("we"))
tssb = tss.with_columns((pl.col("tss") // BIN * BIN).alias("bin_start"))
cand = (bins_of(win, "ccre_id", "ws", "we").join(tssb, on=KEY, how="inner")
          .join(hit.select("ccre_id", "ccre_class", "start", "end"), on="ccre_id")
          .with_columns(pl.when((pl.col("tss") >= pl.col("start")) & (pl.col("tss") < pl.col("end"))).then(0)
                          .when(pl.col("tss") < pl.col("start")).then(pl.col("start") - pl.col("tss"))
                          .otherwise(pl.col("tss") - (pl.col("end") - 1)).alias("distance_bp"))
          .filter(pl.col("distance_bp") <= MAX_SCAN))
per_gene = (cand.group_by("ccre_id", "ccre_class", "gene_id", "gene_name", "gene_type").agg(pl.col("distance_bp").min(), pl.col("tss").sort_by(["distance_bp", "tss"]).first().alias("nearest_tss"))
                .with_columns(pl.col("distance_bp").min().over("ccre_id").alias("_dmin"))
                .with_columns((pl.col("distance_bp") == pl.col("_dmin")).alias("is_nearest_gene")).drop("_dmin"))
nearest = per_gene.group_by("ccre_id", "ccre_class").agg(pl.col("distance_bp").min().alias("nearest_tss_bp"))
nearest = hit.select("ccre_id", "ccre_class").join(nearest, on=["ccre_id", "ccre_class"], how="left")   # null = no TSS within MAX_SCAN
CUTS = [1000, 2000, 5000, 10000, 25000, 50000, 100000, MAX_SCAN]
dist_rows = []
for (cls,), sub in nearest.group_by(["ccre_class"]):
    d = sub["nearest_tss_bp"]
    row = dict(ccre_class=cls, n_ccres=sub.height, n_no_tss_within_scan=int(d.null_count()),
               p10=d.quantile(0.10), p25=d.quantile(0.25), median=d.median(), p75=d.quantile(0.75), p90=d.quantile(0.90))
    for c in CUTS:
        row[f"n_within_{c}"] = int((d <= c).sum())
    dist_rows.append(row)
distdf = pl.DataFrame(dist_rows).sort("ccre_class")
distdf.write_csv(f"{OUT}/net_ccre_tss_distance.tsv", separator="\t")
cg = (per_gene.with_columns(pl.when(pl.col("ccre_class") == "PLS").then(PLS_DIST).otherwise(ELS_DIST).alias("threshold_bp"))
              .filter(pl.col("distance_bp") <= pl.col("threshold_bp"))
              .join(genes.select("gene_id", "omim_morbid_strict", "omim_any_phenotype", "omim_mim_numbers", "omim_symbol"), on="gene_id", how="left")
              .sort(["ccre_id", "distance_bp", "gene_id"]))
print(f"cCRE->gene within threshold (PLS {PLS_DIST:,}, ELS {ELS_DIST:,}): {cg.height:,} links, {cg['ccre_id'].n_unique():,} cCREs, {cg['gene_id'].n_unique():,} genes", flush=True)

# ---------------------------------------------------------------- 5. node tables
v = (v.join(vg.group_by("rec_id").agg(pl.len().alias("n_genes"), pl.col("omim_morbid_strict").any().alias("in_omim_morbid_gene"),
                                     pl.col("gene_name").sort().str.join(",").alias("gene_names")), on="rec_id", how="left")
       .join(vc.group_by("rec_id").agg(pl.len().alias("n_ccres"), pl.col("ccre_class").unique().sort().str.join(",").alias("ccre_classes")), on="rec_id", how="left")
       .with_columns(pl.col("n_genes").fill_null(0), pl.col("n_ccres").fill_null(0), pl.col("in_omim_morbid_gene").fill_null(False))
       .with_columns((pl.col("n_genes") > 0).alias("in_gene"), (pl.col("n_ccres") > 0).alias("in_ccre")))
gene_nodes = (genes.filter(pl.col("gene_id").is_in(pl.concat([vg["gene_id"], cg["gene_id"]]).unique()))
                   .join(vg.group_by("gene_id").agg(pl.len().alias("n_variants_in_gene"), (pl.col("tier") == "PLP").sum().alias("n_PLP_in_gene")), on="gene_id", how="left")
                   .join(cg.group_by("gene_id").agg(pl.len().alias("n_ccres_linked")), on="gene_id", how="left")
                   .with_columns([pl.col(c).fill_null(0) for c in ("n_variants_in_gene", "n_PLP_in_gene", "n_ccres_linked")]))
regions = (uni.group_by("region_id").agg(pl.col("contig").first(), pl.col("bin_start").min().alias("start"), pl.col("bin_end").max().alias("end"), pl.len().alias("n_bins"),
                                          pl.col("breadth").max().alias("breadth_max"), pl.col("frac_nonsimple").max().alias("frac_nonsimple_max"),
                                          pl.col("frac_nonsimple").mean().alias("frac_nonsimple_mean"),
                                          *modal("recurrence_class"),
                                          *modal("dominant_motif"),
                                          pl.col("dst_presence.is_distorted").max().alias("dst_presence.is_distorted_max"),
                                          pl.col("q_presence.is_distorted").min().alias("q_presence.is_distorted_min"),
                                          pl.col("dst_value.leakage").max().alias("dst_value.leakage_max"))
              .join(v.group_by("region_id").agg(pl.len().alias("n_variants"), (pl.col("tier") == "PLP").sum().alias("n_PLP"), (pl.col("tier") == "VUS").sum().alias("n_VUS"),
                                                pl.col("in_gene").sum().alias("n_in_gene"), pl.col("in_ccre").sum().alias("n_in_ccre")), on="region_id", how="left")
              .join(vg.join(v.select("rec_id", "region_id"), on="rec_id").group_by("region_id").agg(pl.col("gene_name").unique().sort().str.join(",").alias("genes"),
                                                                                                  pl.col("gene_name").filter(pl.col("omim_morbid_strict")).unique().sort().str.join(",").alias("omim_morbid_genes")), on="region_id", how="left")
              .with_columns([pl.col(c).fill_null(0) for c in ("n_variants", "n_PLP", "n_VUS", "n_in_gene", "n_in_ccre")])
              .sort(["contig", "start", "region_id"]))

# ---------------------------------------------------------------- 6. funnel
DEFS = [("frac_nonsimple>0", pl.col("frac_nonsimple") > 0)] + [(f"frac_nonsimple>={t}", pl.col("frac_nonsimple") >= t) for t in (0.05, 0.10, 0.25, 0.50, 0.90)] + \
       [("breadth>=0.8", pl.col("breadth") >= 0.8)] + [(f"class={c}", pl.col("recurrence_class") == c) for c in ("private", "shared", "reference_defect", "mixed")] + \
       [("q_presence.is_distorted<0.05", pl.col("q_presence.is_distorted") < 0.05)]
TIERS = [("nonbenign_all", None), ("PLP", "PLP"), ("VUS", "VUS"), ("Conflicting", "Conflicting"), ("Other", "Other")]
rows = []
for dname, expr in DEFS:
    bins_d = uni.filter(expr)
    vv = v.filter(pl.col("bin_start").is_in(bins_d["bin_start"]) & pl.col("contig").is_in(bins_d["contig"])).join(bins_d.select(KEY), on=KEY, how="semi")
    for tname, tier in TIERS:
        vt = vv if tier is None else vv.filter(pl.col("tier") == tier)
        ids = vt["rec_id"]
        g = vg.filter(pl.col("rec_id").is_in(ids)); c = vc.filter(pl.col("rec_id").is_in(ids))
        cl = cg.filter(pl.col("ccre_id").is_in(c["ccre_id"].unique()))
        gset = genes.filter(pl.col("gene_id").is_in(g["gene_id"].unique())); lg = genes.filter(pl.col("gene_id").is_in(cl["gene_id"].unique()))
        rows.append(dict(region_def=dname, tier=tname, n_bins=bins_d.height, **n_runs(bins_d),
                         n_variants=vt.height, n_var_in_gene=g["rec_id"].n_unique(), n_var_in_ccre=c["rec_id"].n_unique(),
                         n_var_in_gene_or_ccre=pl.concat([g["rec_id"], c["rec_id"]]).n_unique(),
                         n_var_in_PLS=c.filter(pl.col("ccre_class") == "PLS")["rec_id"].n_unique(), n_var_in_pELS=c.filter(pl.col("ccre_class") == "pELS")["rec_id"].n_unique(),
                         n_var_in_dELS=c.filter(pl.col("ccre_class") == "dELS")["rec_id"].n_unique(),
                         n_genes=gset.height, n_genes_protein_coding=gset.filter(pl.col("gene_type") == "protein_coding").height,
                         n_genes_omim_morbid=int(gset["omim_morbid_strict"].sum()), n_genes_omim_any=int(gset["omim_any_phenotype"].sum()),
                         n_var_in_omim_morbid_gene=g.filter(pl.col("omim_morbid_strict"))["rec_id"].n_unique(),
                         n_ccres=c["ccre_id"].n_unique(), n_ccres_linked_to_gene=cl["ccre_id"].n_unique(),
                         n_ccre_linked_genes=lg.height, n_ccre_linked_genes_omim_morbid=int(lg["omim_morbid_strict"].sum()),
                         n_var_in_ccre_linked_to_omim_morbid=c.filter(pl.col("ccre_id").is_in(cl.filter(pl.col("omim_morbid_strict"))["ccre_id"].unique()))["rec_id"].n_unique()))
funnel = pl.DataFrame(rows)
funnel = funnel.with_columns(pl.lit(n_nonbenign_all).alias("n_nonbenign_genomewide"), pl.lit(n_bins_all).alias("n_bins_genomewide"))
funnel.write_csv(f"{OUT}/net_funnel.tsv", separator="\t")

# ---------------------------------------------------------------- 7. write
uni.write_csv(f"{OUT}/net_intervals.tsv", separator="\t")
regions.write_csv(f"{OUT}/net_regions.tsv", separator="\t")
v.sort(["contig", "pos", "rec_id"]).write_csv(f"{OUT}/net_variants.tsv", separator="\t")
vg.select(["rec_id", "tier", "gene_id", "gene_name", "gene_type", "strand", "omim_morbid_strict", "omim_any_phenotype", "omim_mim_numbers", "omim_symbol", "omim_inheritance"]
          + [c for c in vg.columns if c.startswith("gene_dst") or c == "gene_n_bins_total"] + ["omim_phenotypes"]
          ).sort(["rec_id", "gene_id"]).write_csv(f"{OUT}/net_variant_gene.tsv", separator="\t")
vc.sort(["rec_id", "ccre_id"]).write_csv(f"{OUT}/net_variant_ccre.tsv", separator="\t")
cg.write_csv(f"{OUT}/net_ccre_gene.tsv", separator="\t")
gene_nodes.write_csv(f"{OUT}/net_gene_omim.tsv", separator="\t")
json.dump(dict(pls_dist=PLS_DIST, els_dist=ELS_DIST, max_scan=MAX_SCAN, clinvar=CLIN, recurrence=REC, gtf=GTF, ccre=CCRE, omim=OMIM,
               n_bins_genomewide=n_bins_all, n_universe_bins=uni.height, n_universe_regions=int(uni["region_id"].n_unique()),
               n_clinvar_records=n_clinvar_all, n_nonbenign_genomewide=n_nonbenign_all, n_nonbenign_on_universe=v.height,
               nonbenign_definition="sig_class not in {B, LB, B/LB}", tiers={"PLP": ["P", "LP", "P/LP"], "VUS": ["VUS"], "Conflicting": ["Conflicting"], "Other": ["Other", "Not provided"]},
               universe_definition="bins with >= 1 of 464 lattice haplotypes non-simple (frac_nonsimple > 0)"),
          open(f"{OUT}/net_params.json", "w"), indent=1)
with pl.Config(tbl_rows=80, tbl_width_chars=240):
    print("\n=== cCRE -> nearest TSS distance by class (cCREs holding non-benign variants on universe bins) ===")
    print(distdf)
    print("\n=== funnel ===")
    print(funnel.select("region_def", "tier", "n_bins", "n_variants", "n_var_in_gene", "n_genes", "n_genes_omim_morbid", "n_var_in_ccre", "n_var_in_PLS", "n_var_in_pELS", "n_var_in_dELS",
                        "n_ccres", "n_ccres_linked_to_gene", "n_ccre_linked_genes", "n_ccre_linked_genes_omim_morbid"))
print(f"wrote {OUT}/net_*.tsv", flush=True)
