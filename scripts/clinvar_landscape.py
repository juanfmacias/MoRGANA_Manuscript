"""Figure 7 inputs: the ClinVar clinical-significance landscape in recurrence x D_ST space.

Juan, 2026-09-13, panel by panel:
  A-D  one 2D binned ABSOLUTE-COUNT map per clinical class (Benign / VUS / Likely pathogenic / Pathogenic) in the
       same recurrence x D_ST coordinate system, plus both marginals. Identical axes, bins and count scales.
  E-G  gate on a minimum recurrence, stratify the recurrent intervals into a few D_ST levels, then count variants
       by D_ST stratum x clinical class in three contexts: any cCRE (E), coding exons (F), non-coding exons (G),
       OMIM-restricted where the set is large enough.
       The strata are WRIGHT-STYLE BANDS (little < 0.05, moderate 0.05-0.15, great 0.15-0.25, very_great >= 0.25),
       replacing the quantiles this script first used -- Juan, 2026-09-14.
  H    OMIM disease terms / genes ranked by burden of NON-BENIGN records in distorted intervals, normalised by
       eligible sequence length (per Mb and observed/expected), keeping the D_ST strata.
  S    supplementary: allele frequency across the same landscape.

THE TWO AXES, and the trap in the second one.
  recurrence  = n_nonsimple / n_assemblies per 1 kb GRCh38 bin, from cohort_recurrence (464 lattice haplotypes).
                Equals `breadth` since the 2026-09-13 all-non-simple ruling.
  D_ST        = presence D_ST on is_distorted (456-haplotype arm, autosomes), the quantity every ancestry statement
                in this project uses, and the axis stays presence -- Juan closed that question 2026-09-14, and for
                an indicator metric the value arm is the same partition anyway. It is UNDEFINED, not zero, where a
                bin is invariant -- every haplotype distorted (or none) leaves no variance to partition, and those
                bins are exactly the most recurrent ones. Dropping them would silently empty the right-hand column
                of every panel, so they get three levels of their own: `invariant_all` (everybody distorted, the
                recurrent edge), `invariant_none` (nobody) and `no_dst_call` (not scored by the D_ST arm).
                `dst_value_leakage` is carried as a DIAGNOSTIC for the invariant bins -- it partitions leakage
                magnitude, a different question -- and is not an alternative axis.

CONTEXTS ARE EXACT, not bin-level: a variant's coding / non-coding-exon status comes from point-in-interval against
GENCODE v37 basic CDS, UTR and exon intervals, and its cCRE status from the SCREEN BEDs, the same way the ClinVar
network did it. The 1 kb bin annotation would call a variant "coding" whenever its bin touches any CDS.

EMITS (all TSV, into <out>/figure7/):
  variants.tsv.gz            one row per ClinVar record on an autosomal 1 kb bin: class, stars, recurrence, D_ST,
                             q, stratum, context flags, gene, OMIM, AF -- the table every panel is cut from. It
                             also carries `rec_bin` and `dst_bin`, the EXACT axes panels A-D are aggregated on, so
                             re-cutting from the row level cannot disagree with the aggregated tables.
  panelAD_grid.tsv           2D counts: class x recurrence bin x D_ST bin
  panelAD_marginal_*.tsv     the two marginals of the same grid
  panelEG_counts.tsv         context x D_ST stratum x class counts (gated on recurrence), with an OMIM-only copy
  panelH_genes.tsv           OMIM gene x D_ST stratum: non-benign counts, eligible bp, per Mb, observed/expected
  panelH_terms.tsv           the same rolled up to OMIM phenotype terms
  supp_af.tsv                AF summary per recurrence x D_ST cell
  figure7_params.json        every threshold, bin edge and count this run used

Usage: clinvar_landscape.py <packet_dir> [--min-recurrence 24] [--q 0.05]
"""
import atexit
import gzip
import json
import os
import resource
import re
import sys

import polars as pl

from gossamer import features as F

# seff samples every ~30 s and missed this job's peak entirely (it reported 6.21 GB for a run that was then
# oom_killed at 24G). Print the true high-water mark so the driver can be right-sized from a real number.
atexit.register(lambda: print(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB", flush=True))

D = sys.argv[1].rstrip("/")
MIN_REC = int(sys.argv[sys.argv.index("--min-recurrence") + 1]) if "--min-recurrence" in sys.argv else 24
# `--strata` is gone: the strata are Wright bands now, not a count of quantiles (Juan, 2026-09-14).
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
ANA = f"{D}/analysis"
OUT = f"{ANA}/figure7"
CLIN = f"{ANA}/clinvar/clinvar.20260905.dst.parquet"
REC = f"{D}/cohort_recurrence.parquet"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
OMIM = "/scratch/twlab/Juan/GOSSAMER_Data/refs/omim_genemap2_parsed.tsv"
BIN = 1000
KEY = ["contig", "bin_start"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
os.makedirs(OUT, exist_ok=True)
params = {"min_recurrence_haplotypes": MIN_REC, "q": Q, "bin_size": BIN,
          "scope": "autosomes only (pCLAI calls nothing on chrX/chrY, so D_ST is autosome-only)"}


def cols_present(path, wanted):
    have = pl.scan_parquet(path).collect_schema().names()
    return [c for c in wanted if c in have]


# ---------------------------------------------------------------- 1. the bin landscape (ALL bins, not the universe)
rec = (pl.read_parquet(REC, columns=["contig", "start", "n_assemblies", "n_simple", "n_distorted", "breadth",
                                     "recurrence_class", "dominant_motif"])
         .rename({"start": "bin_start"})
         .filter(pl.col("contig").is_in(AUTOSOMES))
         .with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple")))
rec = rec.with_columns((pl.col("n_nonsimple") / pl.col("n_assemblies")).alias("frac_nonsimple"))
params["n_bins_autosomal"] = rec.height

dd = f"{ANA}/cohort.dst_is_distorted.parquet"
dst = (pl.read_parquet(dd, columns=cols_present(dd, ["contig", "start", "n_hap", "frac_hap_distorted", "dst_presence",
                                                     "invariance_presence"]))
         .rename({"start": "bin_start", "dst_presence": "dst", "invariance_presence": "invariance"}))
dl = f"{ANA}/cohort.dst_ref_align_source_leakage.parquet"
dstv = (pl.read_parquet(dl, columns=["contig", "start", "dst_value"]).rename({"start": "bin_start", "dst_value": "dst_value_leakage"}))
qp = f"{ANA}/null/presence/cohort.dst_null.is_distorted.parquet"
qq = pl.read_parquet(qp, columns=["contig", "start", "q_bh"]).rename({"start": "bin_start", "q_bh": "q"})
bins = rec.join(dst, on=KEY, how="left").join(dstv, on=KEY, how="left").join(qq, on=KEY, how="left")

# D_ST strata: WRIGHT-STYLE BANDS, not quantiles of the data. Juan, 2026-09-14 (relayed by FATA): "those values
# seem nonsensical... there are more normal population differentiation thresholds to use." The quantile version cut
# at 0.007965 / 0.019778 / 0.050135, so three of its four strata subdivided Wright's "little differentiation" band
# and the fourth lumped moderate + great + very great into one — a scale set by how thin the tail is rather than by
# anything about differentiation. Borrowed from the F_ST convention and to be captioned as borrowed: presence D_ST
# is a variance COMPONENT, not a ratio, so these are conventional reference points and not a published D_ST scale.
WRIGHT = [(0.05, "little"), (0.15, "moderate"), (0.25, "great")]     # (exclusive upper bound, label)
WRIGHT_TOP = "very_great"
gated = bins.filter((pl.col("n_nonsimple") >= MIN_REC) & pl.col("dst").is_not_null())
edges = [e for e, _ in WRIGHT]
params["dst_stratum_edges"] = edges
params["dst_stratum_basis"] = (f"Wright-style bands on presence D_ST — little < 0.05, moderate 0.05-0.15, great "
                               f"0.15-0.25, very_great >= 0.25 — applied to the {gated.height:,} autosomal bins "
                               f"with >= {MIN_REC} non-simple haplotypes and a defined D_ST. Borrowed from the "
                               f"F_ST convention; D_ST is a variance component, not a ratio, so the band names "
                               f"are borrowed and must be captioned as such.")
# Three ways a bin can have no D_ST, and they are opposite ends of the landscape, so they are separate levels:
# every haplotype distorted (the recurrent right-hand edge -- SORD exon 9), none distorted (the quiet genome), and
# the bin not scored by the D_ST arm at all. `frac_hap_distorted` is the 456-haplotype arm's own fraction.
INV = (pl.when(pl.col("frac_hap_distorted") == 1.0).then(pl.lit("invariant_all"))
         .when(pl.col("frac_hap_distorted") == 0.0).then(pl.lit("invariant_none"))
         .otherwise(pl.lit("no_dst_call")))
lab = pl.when(pl.col("dst").is_null()).then(INV)
for e, name in WRIGHT:
    lab = lab.when(pl.col("dst") < e).then(pl.lit(name))      # half-open [lo, hi): 0.05 itself is `moderate`
lab = lab.otherwise(pl.lit(WRIGHT_TOP))
params["dst_stratum_order"] = (["invariant_none"] + [n for _, n in WRIGHT] + [WRIGHT_TOP]
                               + ["invariant_all", "no_dst_call"])
bins = bins.with_columns(lab.alias("dst_stratum"),
                         (pl.col("q") < Q).fill_null(False).alias("q_sig"),
                         (pl.col("n_nonsimple") >= MIN_REC).alias("recurrent"))
bins = bins.with_columns((pl.col("recurrent") & pl.col("q_sig")).alias("ancestry_differentiated"))
print(f"bins: {bins.height:,} autosomal; recurrent (>= {MIN_REC}) {bins['recurrent'].sum():,}; "
      f"D_ST undefined {bins.filter(pl.col('dst').is_null()).height:,} "
      f"({dict(bins.filter(pl.col('dst').is_null()).group_by('dst_stratum').len().iter_rows())}); strata edges {edges}", flush=True)

# ---------------------------------------------------------------- 2. the variants
vcols = ["contig", "pos", "start", "variation_id", "ref", "alt", "sig_class", "stars", "clnrevstat", "clndn",
         "gene_symbol", "geneinfo", "clnvc", "mc", "rs", "af_esp", "af_exac", "af_tgp"]
v = (pl.read_parquet(CLIN, columns=cols_present(CLIN, vcols)).rename({"start": "bin_start"})
       .filter(pl.col("contig").is_in(AUTOSOMES)))
params["n_clinvar_autosomal_records"] = v.height          # before the bin join
CLASS = (pl.when(pl.col("sig_class").is_in(["B", "LB", "B/LB"])).then(pl.lit("Benign"))
           .when(pl.col("sig_class") == "VUS").then(pl.lit("VUS"))
           .when(pl.col("sig_class") == "LP").then(pl.lit("Likely pathogenic"))
           .when(pl.col("sig_class").is_in(["P", "P/LP"])).then(pl.lit("Pathogenic"))
           .when(pl.col("sig_class") == "Conflicting").then(pl.lit("Conflicting"))
           .otherwise(pl.lit("Other")))
v = v.with_columns(CLASS.alias("clinical_class")).join(bins, on=KEY, how="inner")
params["n_clinvar_on_scored_bin"] = v.height             # after it: a record whose bin is absent from cohort_recurrence drops
print(f"ClinVar records on an autosomal bin: {v.height:,}; by class {dict(v.group_by('clinical_class').len().iter_rows())}", flush=True)

# ---------------------------------------------------------------- 3. exact contexts (point in interval)
def explode_intervals(df, name):
    """(chrom, bin_start, feature rows) -> the bins each interval touches, for a bin-keyed join before the exact test."""
    d = df.select("chrom", "start", "end", "feature_id",
                  (pl.col("strand") if "strand" in df.columns else pl.lit(".")).alias("strand"))
    return (F.bin_overlaps(d, BIN)                      # bin_overlaps carries strand through its group_by; keep it
              .select(pl.col("chrom").alias("contig"), "bin_start", "feature_id").unique())


cds = F.read_gtf(GTF, feature="CDS", group_by="gene_name")
utr = F.read_gtf(GTF, feature="UTR", group_by="gene_name")
exon = F.read_gtf(GTF, feature="exon", group_by="gene_name", keep_attrs=("gene_id", "gene_type"))
genes = F.read_gtf(GTF, feature="gene", group_by="gene_name", keep_attrs=("gene_id", "gene_type"))
coding_tx_genes = set(cds["feature_id"].to_list())
exon_nc = exon.filter(~pl.col("feature_id").is_in(list(coding_tx_genes)))   # exons of genes with NO CDS anywhere


def hit(vdf, feats, flag):
    """Exact point-in-interval: a variant's pos (1-based) lies in [start, end) of some feature."""
    fb = explode_intervals(feats.rename({"chrom": "chrom"}), flag)
    cand = vdf.select("variation_id", "contig", "bin_start", "pos").join(fb, on=KEY, how="inner")
    j = (cand.join(feats.select(pl.col("chrom").alias("contig"), "start", "end", "feature_id"), on=["contig", "feature_id"], how="inner")
             .filter((pl.col("pos") > pl.col("start")) & (pl.col("pos") <= pl.col("end"))))
    # A point can sit in several overlapping gene models. `unique()` keeps an ARBITRARY one and polars does not
    # promise which, so two runs of this script disagreed on 2,149 variants' gene. Pick deterministically: the
    # most specific interval (shortest), ties by name, and record how many models the point was in.
    return (j.with_columns((pl.col("end") - pl.col("start")).alias("_len"))
              .group_by("variation_id")
              .agg(pl.col("feature_id").sort_by(["_len", "feature_id"]).first().alias(f"{flag}_gene"),
                   pl.col("feature_id").n_unique().alias(f"{flag}_n_models")))


v = v.join(hit(v, cds, "cds"), on="variation_id", how="left")
v = v.join(hit(v, utr, "utr"), on="variation_id", how="left")
v = v.join(hit(v, exon_nc, "exon_nc"), on="variation_id", how="left")
v = v.join(hit(v, genes, "gene"), on="variation_id", how="left")

ccre_frames = []
for cls in ("PLS", "pELS", "dELS"):
    p = f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz"      # the SCREEN BEDs as they are named on disk (checked 2026-09-13)
    if not os.path.exists(p):
        cand = [x for x in os.listdir(CCRE) if f"_{cls}." in x and x.endswith((".bed", ".bed.gz"))]
        p = f"{CCRE}/{cand[0]}" if cand else None
    if p:
        b = F.read_bed(p)
        b = b.rename({c: n for c, n in zip(b.columns[:3], ("chrom", "start", "end"))})
        b = b.with_columns((pl.lit(cls) + pl.lit(":") + pl.int_range(pl.len()).cast(pl.Utf8)).alias("feature_id"),
                           pl.lit(cls).alias("ccre_class"))
        ccre_frames.append(b.select("chrom", "start", "end", "feature_id", "ccre_class"))
ccre = pl.concat(ccre_frames) if ccre_frames else None
if ccre is not None:
    cb = explode_intervals(ccre, "ccre")
    cand = v.select("variation_id", "contig", "bin_start", "pos").join(cb, on=KEY, how="inner")
    j = (cand.join(ccre.select(pl.col("chrom").alias("contig"), "start", "end", "feature_id", "ccre_class"),
                   on=["contig", "feature_id"], how="inner")
             .filter((pl.col("pos") > pl.col("start")) & (pl.col("pos") <= pl.col("end"))))
    v = v.join(j.group_by("variation_id").agg(pl.col("ccre_class").unique().sort().str.join(",").alias("ccre_class")),
               on="variation_id", how="left")
else:
    v = v.with_columns(pl.lit(None, dtype=pl.Utf8).alias("ccre_class"))

v = v.with_columns(pl.col("cds_gene").is_not_null().alias("in_cds"),
                   pl.col("utr_gene").is_not_null().alias("in_utr"),
                   pl.col("exon_nc_gene").is_not_null().alias("in_exon_noncoding"),
                   pl.col("ccre_class").is_not_null().alias("in_ccre"))
v = v.with_columns((pl.col("in_cds") | pl.col("in_utr")).alias("in_exon_coding"))

# genemap2 as parsed by the refs step: approved_symbol / phenotypes / morbid_strict (columns checked 2026-09-13).
# `morbid_strict` is the same flag the ClinVar network used, so the two figures agree on what "an OMIM gene" is.
om = pl.read_csv(OMIM, separator="\t", infer_schema_length=10000)
# 12 approved symbols carry more than one genemap2 row (PAR genes, IGH) and one of them, CSF2RA, disagrees on
# morbid_strict between its two rows -- so collapse them explicitly rather than letting unique() pick one.
om = (om.filter(pl.col("approved_symbol").is_not_null() & (pl.col("approved_symbol") != ""))
        .select(pl.col("approved_symbol").alias("gene"), pl.col("phenotypes").alias("omim_phenotypes"),
                (pl.col("morbid_strict").cast(pl.Utf8).str.to_lowercase() == "true").alias("omim_morbid"))
        .group_by("gene")
        .agg(pl.col("omim_phenotypes").drop_nulls().unique().sort().str.join(";;").alias("omim_phenotypes"),
             pl.col("omim_morbid").any().alias("omim_morbid"))
        .with_columns(pl.col("omim_phenotypes").replace("", None)))
v = v.with_columns(pl.coalesce("cds_gene", "utr_gene", "exon_nc_gene", "gene_gene").alias("gene"))
v = v.join(om, on="gene", how="left").with_columns(pl.col("omim_morbid").fill_null(False))
# ---------------------------------------------------------------- 4. the panel A-D axes, ON the variant table
# These two columns are cut BEFORE the row-level table is written, not after, so `variants.tsv.gz` carries the exact
# axes the aggregated panels were built on. FATA, 2026-09-14: joining the row-level table to the panelAD_* tables
# meant re-deriving the binning from `invariance`, whose vocabulary is the D_ST table's (invariant_clean /
# invariant_distorted / null) and not this script's — reconcilable, but a silent four-million-record trap. Both
# vocabularies now sit in the same file and `dst_bin` is the one the panels use.
REC_EDGES = [0, 1, 2, 6, 12, 24, 47, 93, 186, 279, 372, 464]        # haplotype counts: 0, 1, singletons ... ~100%
# 0.15 and 0.25 are Wright band boundaries, so the bands are assemblable from the aggregated grid without splitting
# a bin (FATA's second finding, 2026-09-14): little = the two bins below 0.05, moderate = [0.05,0.1)+[0.1,0.15),
# great = [0.15,0.2)+[0.2,0.25), very_great = [0.25,0.4)+[0.4,1.01).
DST_EDGES = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.40, 1.01]
params["recurrence_bin_edges_haplotypes"] = REC_EDGES
params["dst_bin_edges"] = DST_EDGES


def cut(col, edges, undefined="undefined"):
    """Half-open [a,b) labels; the null level is named by the caller (D_ST's null is three different things)."""
    e = pl.when(pl.col(col).is_null()).then(undefined if isinstance(undefined, pl.Expr) else pl.lit(undefined))
    for i in range(len(edges) - 1):
        e = e.when(pl.col(col) < edges[i + 1]).then(pl.lit(f"[{edges[i]},{edges[i+1]})"))
    return e.otherwise(pl.lit(f">={edges[-1]}"))


v = v.with_columns(cut("n_nonsimple", REC_EDGES).alias("rec_bin"),
                   cut("dst", DST_EDGES, undefined=pl.col("dst_stratum")).alias("dst_bin"))
vg = v
with gzip.open(f"{OUT}/variants.tsv.gz", "wb", compresslevel=6) as _fh:   # polars write_csv does not compress by extension
    v.write_csv(_fh, separator="\t")
print(f"-> {OUT}/variants.tsv.gz  {v.height:,} rows x {v.width} cols; in_cds {v['in_cds'].sum():,}, "
      f"in_utr {v['in_utr'].sum():,}, non-coding exon {v['in_exon_noncoding'].sum():,}, cCRE {v['in_ccre'].sum():,}, "
      f"OMIM morbid gene {v['omim_morbid'].sum():,}", flush=True)
print("  D_ST strata (Wright bands): " + str(dict(v.group_by("dst_stratum").len().iter_rows())), flush=True)

grid = (vg.group_by("clinical_class", "rec_bin", "dst_bin").len().rename({"len": "n_variants"})
          .sort("clinical_class", "rec_bin", "dst_bin"))
grid.write_csv(f"{OUT}/panelAD_grid.tsv", separator="\t")
vg.group_by("clinical_class", "rec_bin").len().rename({"len": "n_variants"}).sort("clinical_class", "rec_bin") \
  .write_csv(f"{OUT}/panelAD_marginal_recurrence.tsv", separator="\t")
vg.group_by("clinical_class", "dst_bin").len().rename({"len": "n_variants"}).sort("clinical_class", "dst_bin") \
  .write_csv(f"{OUT}/panelAD_marginal_dst.tsv", separator="\t")

# ---------------------------------------------------------------- 5. panels E-G: contexts by stratum and class
gatedv = v.filter(pl.col("recurrent"))
params["n_variants_recurrent_gate"] = gatedv.height
ctx = []
for name, expr in (("any cCRE", pl.col("in_ccre")), ("coding exon", pl.col("in_exon_coding")),
                   ("non-coding exon", pl.col("in_exon_noncoding"))):
    for omim_only in (False, True):
        sub = gatedv.filter(expr & (pl.col("omim_morbid") if omim_only else pl.lit(True)))
        ctx.append(sub.group_by("dst_stratum", "clinical_class").len().rename({"len": "n_variants"})
                      .with_columns(pl.lit(name).alias("context"), pl.lit(omim_only).alias("omim_morbid_only")))
pl.concat(ctx).select("context", "omim_morbid_only", "dst_stratum", "clinical_class", "n_variants") \
  .sort("context", "omim_morbid_only", "dst_stratum", "clinical_class").write_csv(f"{OUT}/panelEG_counts.tsv", separator="\t")

# ---------------------------------------------------------------- 6. panel H: OMIM burden, length-normalised
# The denominator is ELIGIBLE SEQUENCE, per gene per stratum: the gene's recurrent bins that fall in that stratum
# x 1 kb. Without it the ranking is gene length. obs/exp is a descriptive normalisation of the same rate -- no test
# is run against the catalogue (Juan, 2026-09-12).
NONBENIGN = ~pl.col("clinical_class").is_in(["Benign"])
gene_bp = (F.bin_overlaps(genes.select("chrom", "start", "end", "feature_id", "strand"), BIN)
             .select(pl.col("chrom").alias("contig"), "bin_start", "feature_id")
             .join(bins.select(KEY + ["n_nonsimple", "dst_stratum", "recurrent"]), on=KEY, how="inner"))
elig = (gene_bp.group_by("feature_id").agg(pl.len().alias("gene_bins_total"),
                                           pl.col("recurrent").sum().alias("gene_bins_recurrent")))
rec_bp = gene_bp.filter(pl.col("recurrent"))
per_stratum_bp = rec_bp.group_by("feature_id", "dst_stratum").len().rename({"len": "bins_in_stratum"})

gh = (gatedv.filter(NONBENIGN & pl.col("omim_morbid") & pl.col("gene").is_not_null())
            .group_by("gene", "dst_stratum")
            .agg(pl.len().alias("n_nonbenign"),
                 (pl.col("clinical_class") == "Pathogenic").sum().alias("n_pathogenic"),
                 (pl.col("clinical_class") == "Likely pathogenic").sum().alias("n_likely_pathogenic"),
                 (pl.col("clinical_class") == "VUS").sum().alias("n_vus"),
                 (pl.col("clinical_class") == "Conflicting").sum().alias("n_conflicting"),
                 (pl.col("stars") >= 2).sum().alias("n_two_star_plus")))
gh = (gh.join(per_stratum_bp.rename({"feature_id": "gene"}), on=["gene", "dst_stratum"], how="left")
        .join(elig.rename({"feature_id": "gene"}), on="gene", how="left")
        .with_columns((pl.col("bins_in_stratum") * BIN / 1e6).alias("eligible_Mb")))
gh = gh.with_columns((pl.col("n_nonbenign") / pl.col("eligible_Mb")).alias("variants_per_Mb"))
# Pool over the INTEGER bin counts, not over eligible_Mb: polars sums floats in a nondeterministic thread order,
# so summing Mb moved the reference rate by 1-2 ULPs between runs and rewrote every obs/exp in the file.
rate_global = gh["n_nonbenign"].sum() / max(gh["bins_in_stratum"].sum() * BIN / 1e6, 1e-12)
str_rate = gh.group_by("dst_stratum").agg(
    (pl.col("n_nonbenign").sum() / (pl.col("bins_in_stratum").sum() * BIN / 1e6)).alias("stratum_variants_per_Mb"))
gh = (gh.join(str_rate, on="dst_stratum", how="left")
        .with_columns(pl.lit(rate_global).alias("all_omim_variants_per_Mb"),
                      (pl.col("variants_per_Mb") / rate_global).alias("obs_over_exp_global"),
                      (pl.col("variants_per_Mb") / pl.col("stratum_variants_per_Mb")).alias("obs_over_exp_within_stratum"))
        .sort(["variants_per_Mb", "gene", "dst_stratum"], descending=[True, False, False], nulls_last=True))
        # tie-break by name: 88 of the 289 rows share a rate, and an unsorted tie reorders between runs
gh.write_csv(f"{OUT}/panelH_genes.tsv", separator="\t")
params["panelH_all_omim_variants_per_Mb"] = rate_global

# Terms: one OMIM phenotype can be several genes, so the term's eligible sequence is the DISTINCT recurrent bins of
# its genes in that stratum -- summing per-gene lengths would double-count overlapping models.
g2t = (om.filter(pl.col("omim_morbid") & pl.col("omim_phenotypes").is_not_null())
         .with_columns(pl.col("omim_phenotypes").str.split(";;").alias("_t")).explode("_t")
         .with_columns(pl.col("_t").str.strip_chars().str.replace(r"\s*\[[^]]*\]", "").alias("omim_term"))
         .select("gene", "omim_term").filter(pl.col("omim_term") != "").unique())
term_bp = (rec_bp.rename({"feature_id": "gene"}).join(g2t, on="gene", how="inner")
                 .group_by("omim_term", "dst_stratum")
                 .agg(pl.struct("contig", "bin_start").n_unique().alias("bins_in_stratum"))
                 .with_columns((pl.col("bins_in_stratum") * BIN / 1e6).alias("eligible_Mb")))
th = (gatedv.filter(NONBENIGN & pl.col("omim_morbid") & pl.col("gene").is_not_null())
            .join(g2t, on="gene", how="inner")
            .group_by("omim_term", "dst_stratum")
            .agg(pl.len().alias("n_nonbenign"),
                 (pl.col("clinical_class") == "Pathogenic").sum().alias("n_pathogenic"),
                 (pl.col("clinical_class") == "Likely pathogenic").sum().alias("n_likely_pathogenic"),
                 pl.col("gene").n_unique().alias("n_genes"),
                 pl.col("gene").unique().sort().str.join(",").alias("genes")))
th = (th.join(term_bp, on=["omim_term", "dst_stratum"], how="left")
        .with_columns((pl.col("n_nonbenign") / pl.col("eligible_Mb")).alias("variants_per_Mb"))
        .with_columns((pl.col("variants_per_Mb") / rate_global).alias("obs_over_exp_global"))
        .sort(["variants_per_Mb", "omim_term", "dst_stratum"], descending=[True, False, False], nulls_last=True))
th.write_csv(f"{OUT}/panelH_terms.tsv", separator="\t")

# ---------------------------------------------------------------- 7. supplementary: AF over the landscape
# The three AF panels are different populations and are never averaged; each is reported on its own.
af = (vg.filter(pl.col("af_tgp").is_not_null() | pl.col("af_exac").is_not_null() | pl.col("af_esp").is_not_null())
        .group_by("clinical_class", "rec_bin", "dst_bin")
        .agg(pl.len().alias("n_variants"),
             pl.col("af_tgp").is_not_null().sum().alias("n_af_tgp"),
             pl.col("af_tgp").median().alias("af_tgp_median"),
             pl.col("af_tgp").quantile(0.9).alias("af_tgp_q90"),
             (pl.col("af_tgp") >= 0.05).mean().alias("frac_tgp_common"),
             pl.col("af_exac").is_not_null().sum().alias("n_af_exac"),
             pl.col("af_exac").median().alias("af_exac_median"),
             pl.col("af_esp").is_not_null().sum().alias("n_af_esp"),
             pl.col("af_esp").median().alias("af_esp_median"))
        .sort("clinical_class", "rec_bin", "dst_bin"))
af.write_csv(f"{OUT}/supp_af.tsv", separator="\t")

json.dump(params, open(f"{OUT}/figure7_params.json", "w"), indent=1)
with pl.Config(tbl_rows=40, tbl_width_chars=200):
    print("\n=== panel A-D grid, totals per class ===")
    print(grid.group_by("clinical_class").agg(pl.col("n_variants").sum()).sort("n_variants", descending=True))
    print("\n=== panel E-G (recurrent gate), context x stratum x class ===")
    print(pl.read_csv(f"{OUT}/panelEG_counts.tsv", separator="\t").filter(~pl.col("omim_morbid_only")))
    print("\n=== panel A-D, D_ST axis levels (the undefined column is three different things) ===")
    print(vg.group_by("dst_bin").len().sort("len", descending=True))
    print("\n=== panel H, top OMIM genes by non-benign variants per Mb (>= 5 eligible bins) ===")
    print(gh.filter(pl.col("bins_in_stratum") >= 5).head(15)
            .select("gene", "dst_stratum", "n_nonbenign", "n_pathogenic", "bins_in_stratum", "variants_per_Mb", "obs_over_exp_within_stratum"))
    print("\n=== panel H, top OMIM terms ===")
    print(th.filter(pl.col("bins_in_stratum") >= 5).head(15)
            .select("omim_term", "dst_stratum", "n_nonbenign", "n_genes", "bins_in_stratum", "variants_per_Mb"))
print(f"\n-> {OUT}")
