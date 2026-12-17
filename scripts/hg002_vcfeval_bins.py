"""Per-1kb-bin TP / FP / FN of the HG002 short-read callset against the GIAB v5.0q truth, joined to
HG002's diploid distortion and the GRCh38 bin annotations, with class-level rate tables.

Juan, 2026-09-12: "compare TP, FP, FN rate per interval vs distortion stuff" -> "yes do the per-bin join".

Bin universe = every 1 kb bin touched by the v5.0q smvar benchmark BED, MINUS bins touched by any
"Evaluation too complex" window in vcfeval.log (rtg dropped truth and calls there). Each universe bin
carries conf_bp (confident bp inside it; 1,000 = fully confident), a scope (autosomes / chrX_nonPAR /
chrY_nonPAR / PAR: the truth is haploid on male non-PAR X/Y and the "diploid" stitch is single-haplotype
there) and a dist_class from the diploid stitch's reference motif:
    distorted_ok        motif != simple and status == ok        (the headline class)
    distorted_nosource  motif != simple and status != ok        (attraction's no-syntenic-source branch)
    simple              motif == simple
    no_transport_row    no diploid reference row for the bin
A universe bin with no record in any class is a real zero; bins outside the universe carry no verdict.
Counts per bin, per class (tp, fp in the calls' representation; fn, tp_baseline in the truth's): all,
SNV, multi-allelic, per exact GIAB stratum (13 point-in-interval flags carried on the records), and for
fn also n_fn_at_fp_pos = FN records at a position where an FP record exists (a genotype / allele
mismatch at a site the caller DID call), so n_fn_missed = n_fn - n_fn_at_fp_pos.
Rates are POOLED over the bins of a class (sum / sum), never a mean of per-bin ratios:
    fp_rate        = fp / (tp + fp)                    1 - precision, calls representation
    fn_rate        = fn / (tp_baseline + fn)           1 - recall, truth representation (upper bound on "missed")
    fn_rate_missed = (fn - fn_at_fp_pos) / (tp_baseline + fn)
Distortion metrics for the decile views: the diploid motif's reference-track features (contamination,
coverage_log2 [signed], mapq0_fraction, import_interchrom, in_degree) and the per-haplotype ref_align_*
metrics (mat_/pat_, from <hap>.annotations.reference.tsv); strength is NOT a dial (its meaning changes
with the motif) and donor-only features (leakage, escape_interchrom, reference_specific, synteny_class)
are null on the reference track, so neither is carried.

EMITS <run>/HG002.vcfeval.bins.parquet                 one row per universe bin
      <run>/analysis/vcfeval_by_motif.tsv              rates by scope x motif x status, all bins and conf_bp == 1000
      <run>/analysis/vcfeval_by_metric_decile.tsv      rates by decile of each metric (autosomes, status ok)
      <run>/analysis/vcfeval_within_stratum.tsv        rates within each GIAB stratum, distorted_ok vs simple,
                                                       membership = exact (per-record flags) and bin_touch
      <run>/analysis/vcfeval_by_annotation.tsv         rates by gene_part_bt and every in_* annotation flag
      <run>/analysis/vcfeval_perbin_hist.tsv           per-bin FN / FP count distribution, distorted_ok vs simple
      <run>/analysis/vcfeval_by_zygosity.tsv           rates by zygosity x SNV/indel x dist_class (per record)
      <run>/analysis/vcfeval_hap_concordance.tsv       FN rate by mat/pat motif concordance x dist_class
      <run>/analysis/vcfeval_composition.tsv           motif x status bins: universe vs all diploid reference bins
      <run>/analysis/vcfeval_too_complex.bed           the masked windows (0-based half-open)
Usage: hg002_vcfeval_bins.py
"""
import os
import re

import polars as pl

BIN = 1000
MOT = "/scratch/twlab/Juan/GOSSAMER_Data/hg002"
RUN = f"{MOT}/vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar"       # GOSSAMER join tables (per-bin table, analysis/)
RTG = "/scratch/twlab/Juan/MoRGANA_Data/Benchmarking_Samples/HG002_vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar"  # the rtg run (vcfeval.log read here)
VAR = f"{MOT}/vcfeval/variants"
ANA = f"{RUN}/analysis"
BED = "/ref/twlab/data/Common_References/HG002_NA24385_son_v5.0q/HG002_GRCh38_v5.0q_smvar.benchmark.bed"
ANN = "/scratch/twlab/Juan/GOSSAMER_Data/refs/GRCh38_bin_annotations.1kb.parquet"
KEY = ["chrom", "bin_start"]
CLASSES = ["tp", "fp", "fn", "tp_baseline"]
STRATA = ["alldifficult", "lowmap_or_segdup", "lowmappability", "segdups", "segdups_gt10kb", "MHC", "KIR", "VDJ",
          "L1H_gt500", "tandemrepeats", "homopolymers", "gc85", "gc15"]      # exact per-record flags in_<s>
HAP_METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance"]
DIP_COLS = ["motif", "motif_family", "status", "n_expected_sources", "contamination", "coverage_log2",
            "mapq0_fraction", "import_interchrom", "in_degree"]
PAR = [("chrX", 10_000, 2_781_479), ("chrX", 155_701_382, 156_030_895), ("chrY", 10_000, 2_781_479), ("chrY", 56_887_902, 57_217_415)]
os.makedirs(ANA, exist_ok=True)


def bins_of(intervals: pl.DataFrame, bp_col=None) -> pl.DataFrame:
    """Every (chrom, bin_start) touched by 0-based half-open intervals; with bp_col, the overlap bp per bin."""
    e = (intervals.filter(pl.col("end") > pl.col("start"))
         .with_columns(pl.int_ranges(pl.col("start") // BIN, (pl.col("end") - 1) // BIN + 1).alias("_b"))
         .explode("_b").with_columns((pl.col("_b") * BIN).alias("bin_start")))
    if bp_col is None:
        return e.select(KEY).unique()
    ov = pl.min_horizontal(pl.col("end"), pl.col("bin_start") + BIN) - pl.max_horizontal(pl.col("start"), pl.col("bin_start"))
    return e.with_columns(ov.alias("_ov")).group_by(KEY).agg(pl.col("_ov").sum().alias(bp_col))


def rate(num, den):
    """Pooled rate, null (not NaN / inf) when the denominator is empty."""
    return pl.when(den > 0).then(num / den)


# ---------------------------------------------------------------- universe
bed = pl.read_csv(BED, separator="\t", has_header=False, new_columns=["chrom", "start", "end"],
                  schema_overrides={"chrom": pl.Utf8, "start": pl.Int64, "end": pl.Int64})
uni = bins_of(bed, "conf_bp")
assert uni["conf_bp"].max() <= BIN, "benchmark BED intervals overlap"
tc = []
for line in open(f"{RTG}/vcfeval.log"):
    m = re.search(r"Evaluation too complex .* at reference region (\S+):(\d+)-(\d+)", line)
    if m:  # rtg prints 1-based inclusive
        tc.append((m.group(1), int(m.group(2)) - 1, int(m.group(3))))
tcdf = pl.DataFrame(tc, schema=["chrom", "start", "end"], orient="row")
tcdf.write_csv(f"{ANA}/vcfeval_too_complex.bed", separator="\t", include_header=False)
tcbins = bins_of(tcdf).with_columns(pl.lit(True).alias("in_too_complex"))
n_all = uni.height
uni = (uni.join(tcbins, on=KEY, how="left").filter(pl.col("in_too_complex").is_null()).drop("in_too_complex"))
par = bins_of(pl.DataFrame(PAR, schema=["chrom", "start", "end"], orient="row")).with_columns(pl.lit(True).alias("in_PAR"))
uni = (uni.join(par, on=KEY, how="left").with_columns(pl.col("in_PAR").fill_null(False))
          .with_columns(pl.when(pl.col("in_PAR")).then(pl.lit("PAR"))
                          .when(pl.col("chrom") == "chrX").then(pl.lit("chrX_nonPAR"))
                          .when(pl.col("chrom") == "chrY").then(pl.lit("chrY_nonPAR"))
                          .otherwise(pl.lit("autosomes")).alias("scope")))
print(f"universe: {n_all:,} benchmark bins, {n_all - uni.height:,} removed by {tcdf.height} too-complex windows -> {uni.height:,} bins; "
      f"conf_bp == 1000 on {(uni['conf_bp'] == BIN).sum():,}, < 500 on {(uni['conf_bp'] < 500).sum():,}", flush=True)

# ---------------------------------------------------------------- per-record class tables -> per-bin counts
REC_COLS = KEY + ["pos", "is_snv", "has_star", "is_multiallelic", "zygosity", "motif", "status", "mat_motif", "pat_motif"] + [f"in_{s}" for s in STRATA]
recs = {}
for cls in CLASSES:
    v = pl.read_parquet(f"{VAR}/HG002.vcfeval.{cls.replace('_', '-')}.parquet", columns=REC_COLS)
    v = v.with_columns([pl.col(f"in_{s}").fill_null(False) for s in STRATA]).with_columns(pl.lit(cls).alias("vcfeval_class"))
    recs[cls] = v
fp_pos = recs["fp"].select("chrom", "pos").unique().with_columns(pl.lit(True).alias("at_fp_pos"))
recs["fn"] = recs["fn"].join(fp_pos, on=["chrom", "pos"], how="left").with_columns(pl.col("at_fp_pos").fill_null(False))
print(f"fn records at an fp position: {recs['fn']['at_fp_pos'].sum():,} of {recs['fn'].height:,}", flush=True)

counts = uni
for cls, v in recs.items():
    aggs = [pl.len().alias(f"n_{cls}"), pl.col("is_snv").sum().alias(f"n_{cls}_snv"), pl.col("is_multiallelic").sum().alias(f"n_{cls}_multi"),
            pl.col("has_star").sum().alias(f"n_{cls}_star")] + [pl.col(f"in_{s}").sum().alias(f"n_{cls}_{s}") for s in STRATA]
    if cls == "fn":
        aggs.append(pl.col("at_fp_pos").sum().alias("n_fn_at_fp_pos"))
    c = v.group_by(KEY).agg(aggs)
    outside = c.join(uni.select(KEY), on=KEY, how="anti")
    print(f"  {cls:12s} {v.height:,} records in {c.height:,} bins; {outside[f'n_{cls}'].sum():,} records in "
          f"{outside.height:,} bins outside the universe (dropped)", flush=True)
    counts = counts.join(c, on=KEY, how="left")
ncols = [c for c in counts.columns if c.startswith("n_")]
counts = counts.with_columns([pl.col(c).fill_null(0).cast(pl.Int64) for c in ncols])

# ---------------------------------------------------------------- distortion + annotations
dip_all = pl.read_parquet(f"{MOT}/HG002_diploid.motifs.parquet").filter(pl.col("coordinate_system") == "reference")
dip = dip_all.select(["contig", "start"] + [c for c in DIP_COLS if c in dip_all.columns]).rename({"contig": "chrom", "start": "bin_start"})
for hap in ("mat", "pat"):
    h = (pl.read_parquet(f"{MOT}/HG002_{hap}.motifs.parquet").filter(pl.col("coordinate_system") == "reference")
           .select("contig", "start", "motif").rename({"contig": "chrom", "start": "bin_start", "motif": f"{hap}_motif"}))
    # the per-assembly annotation table's reference-track emission; the metric columns are typed explicitly
    # because the first rows of the mat file have a blank source-leakage and inference would make it text
    a = pl.read_csv(f"{MOT}/HG002_{hap}.annotations.reference.tsv", separator="\t", columns=["contig", "start"] + HAP_METRICS,
                    schema_overrides={"contig": pl.Utf8, "start": pl.Int64, **{m: pl.Float64 for m in HAP_METRICS}})
    a = a.rename({"contig": "chrom", "start": "bin_start", **{m: f"{hap}_{m}" for m in HAP_METRICS}})
    assert all(a.schema[f"{hap}_{m}"] == pl.Float64 for m in HAP_METRICS), a.schema
    for name, frame in ((f"{hap} motifs", h), (f"{hap} annotations", a)):
        assert frame.group_by(KEY).len().filter(pl.col("len") > 1).height == 0, f"{name}: >1 reference row per bin"
    dip = dip.join(h, on=KEY, how="left").join(a, on=KEY, how="left")
assert dip.height == dip.select(KEY).unique().height, "diploid reference rows not unique per bin after joins"
ann = pl.read_parquet(ANN)
bins = counts.join(dip, on=KEY, how="left").join(ann, on=KEY, how="left")
assert bins.height == uni.height, (bins.height, uni.height)
bins = bins.with_columns(pl.col("motif").fill_null("no_transport_row"), pl.col("status").fill_null("no_transport_row"))
bins = bins.with_columns(
    pl.when(pl.col("motif") == "no_transport_row").then(pl.lit("no_transport_row"))
      .when(pl.col("motif") == "simple").then(pl.lit("simple"))
      .when(pl.col("status") == "ok").then(pl.lit("distorted_ok"))
      .otherwise(pl.lit("distorted_nosource")).alias("dist_class"))
bins = bins.with_columns((pl.col("dist_class") == "distorted_ok").alias("distorted_ok"),
                         pl.col("dist_class").is_in(["distorted_ok", "distorted_nosource"]).alias("distorted"))
print("dist_class dtypes ok; metric dtypes:", {c: str(bins.schema[c]) for c in bins.columns if c.startswith(("mat_ref", "pat_ref")) or c in DIP_COLS[4:]}, flush=True)
bins.write_parquet(f"{RUN}/HG002.vcfeval.bins.parquet")
print(f"wrote {bins.height:,} bins x {bins.width} cols -> {RUN}/HG002.vcfeval.bins.parquet", flush=True)

# ---------------------------------------------------------------- rate machinery
AGG = [pl.len().alias("n_bins"), pl.col("distorted_ok").sum().alias("n_bins_distorted_ok"), pl.col("conf_bp").sum().alias("conf_bp")] + \
      [pl.col(c).sum() for c in ("n_tp", "n_fp", "n_fn", "n_tp_baseline", "n_fn_at_fp_pos", "n_tp_snv", "n_fp_snv", "n_fn_snv", "n_tp_baseline_snv",
                                 "n_fn_multi", "n_fp_multi", "n_fn_star")]
RATES = [
    rate(pl.col("n_fp"), pl.col("n_tp") + pl.col("n_fp")).alias("fp_rate"),
    rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"),
    rate(pl.col("n_fn") - pl.col("n_fn_at_fp_pos"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate_missed"),
    rate(pl.col("n_fp_snv"), pl.col("n_tp_snv") + pl.col("n_fp_snv")).alias("fp_rate_snv"),
    rate(pl.col("n_fn_snv"), pl.col("n_tp_baseline_snv") + pl.col("n_fn_snv")).alias("fn_rate_snv"),
    rate(pl.col("n_fp") - pl.col("n_fp_snv"), pl.col("n_tp") - pl.col("n_tp_snv") + pl.col("n_fp") - pl.col("n_fp_snv")).alias("fp_rate_indel"),
    rate(pl.col("n_fn") - pl.col("n_fn_snv"), pl.col("n_tp_baseline") - pl.col("n_tp_baseline_snv") + pl.col("n_fn") - pl.col("n_fn_snv")).alias("fn_rate_indel"),
    rate(pl.col("n_fn_multi"), pl.col("n_fn")).alias("fn_frac_multiallelic"),
    rate(pl.col("n_fp_multi"), pl.col("n_fp")).alias("fp_frac_multiallelic"),
]
tot = bins.select(AGG).with_columns(RATES)
FP0, FN0, FNM0 = tot["fp_rate"][0], tot["fn_rate"][0], tot["fn_rate_missed"][0]
RATIOS = [(pl.col("fp_rate") / FP0).alias("fp_rate_ratio"), (pl.col("fn_rate") / FN0).alias("fn_rate_ratio"), (pl.col("fn_rate_missed") / FNM0).alias("fn_rate_missed_ratio")]
print(f"genome (universe): fp_rate {FP0:.5f}  fn_rate {FN0:.5f}  fn_rate_missed {FNM0:.5f}", flush=True)


def table(df, by, label=None):
    t = df.group_by(by).agg(AGG).with_columns(RATES).with_columns(RATIOS)
    return t.with_columns(pl.lit(label).alias("view")) if label else t


auto = bins.filter(pl.col("scope") == "autosomes")
two = bins.filter(pl.col("dist_class").is_in(["distorted_ok", "simple"]))     # the two-level contrast, no_transport_row and nosource excluded
auto2 = two.filter(pl.col("scope") == "autosomes")

# 1. by scope x motif x status; all bins and fully-confident bins only (sensitivity)
by_motif = pl.concat([table(bins, ["scope", "motif", "status"]).with_columns(pl.lit("all").alias("conf")),
                      table(bins.filter(pl.col("conf_bp") == BIN), ["scope", "motif", "status"]).with_columns(pl.lit("conf_bp_1000").alias("conf"))],
                     how="diagonal").sort(["conf", "scope", "fn_rate"], descending=[False, False, True], nulls_last=True)
by_motif.write_csv(f"{ANA}/vcfeval_by_motif.tsv", separator="\t")

# 2. by decile of each metric, autosomes, status == ok bins only; "zero" = metric exactly 0, deciles over the
#    non-zero values with rank("min") so tied values share a decile (decile sizes then differ; metric_min/max say so)
metrics = [c for c in ("contamination", "coverage_log2", "mapq0_fraction", "import_interchrom", "in_degree",
                       "mat_ref_align_source_leakage", "pat_ref_align_source_leakage",
                       "mat_ref_align_sink_contamination", "pat_ref_align_sink_contamination",
                       "mat_ref_align_coverage_imbalance", "pat_ref_align_coverage_imbalance") if c in bins.columns]
assert metrics, bins.columns
scored = auto.filter(pl.col("status") == "ok")
rows = []
for m in metrics:
    s = scored.with_columns(pl.col(m).cast(pl.Float64, strict=False).alias(m)).filter(pl.col(m).is_not_null() & pl.col(m).is_finite())
    if s.height < 1000:
        print(f"  decile view: skipping {m} ({s.height} finite bins)", flush=True); continue
    z = s.filter(pl.col(m) == 0).with_columns(pl.lit(-1, dtype=pl.Int32).alias("decile"))
    nz = s.filter(pl.col(m) != 0)
    nz = nz.with_columns(((pl.col(m).rank("min") - 1) * 10 // max(nz.height, 1)).cast(pl.Int32).alias("decile"))
    t = (pl.concat([z, nz]).group_by("decile")
           .agg(AGG + [pl.col(m).min().alias("metric_min"), pl.col(m).median().alias("metric_median"), pl.col(m).max().alias("metric_max")])
           .with_columns(RATES).with_columns(RATIOS + [pl.lit(m).alias("metric")])
           .with_columns(pl.when(pl.col("decile") < 0).then(pl.lit("zero")).otherwise(pl.col("decile").cast(pl.Utf8)).alias("decile_label")))
    rows.append(t)
by_dec = pl.concat(rows, how="diagonal").sort(["metric", "decile"])
by_dec.write_csv(f"{ANA}/vcfeval_by_metric_decile.tsv", separator="\t")

# 3. within GIAB stratum, distorted_ok vs simple (autosomes). EXACT: per-record point-in-interval flags summed per
#    bin (13 strata). BIN_TOUCH: the annotation table's in_GIAB_* bin membership (15 strata), kept for comparison.
rows = []
for s in STRATA:
    t = (auto2.group_by("dist_class").agg([pl.len().alias("n_bins")] + [pl.col(f"n_{c}_{s}").sum().alias(f"n_{c}") for c in CLASSES])
              .with_columns(rate(pl.col("n_fp"), pl.col("n_tp") + pl.col("n_fp")).alias("fp_rate"),
                            rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"))
              .with_columns(pl.lit(s).alias("stratum"), pl.lit("exact").alias("membership")))
    rows.append(t)
for f in [c for c in bins.columns if c.startswith("in_GIAB_")]:
    sub = auto2.filter(pl.col(f).fill_null(False))
    if sub.height < 200:
        continue
    t = (sub.group_by("dist_class").agg([pl.len().alias("n_bins")] + [pl.col(f"n_{c}").sum() for c in CLASSES])
            .with_columns(rate(pl.col("n_fp"), pl.col("n_tp") + pl.col("n_fp")).alias("fp_rate"),
                          rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"))
            .with_columns(pl.lit(f[8:]).alias("stratum"), pl.lit("bin_touch").alias("membership")))
    rows.append(t)
within = pl.concat(rows, how="diagonal")
piv = (within.pivot(values=["fn_rate", "fp_rate", "n_bins", "n_fn", "n_tp_baseline", "n_fp", "n_tp"], index=["membership", "stratum"], on="dist_class")
             .with_columns(rate(pl.col("fn_rate_distorted_ok"), pl.col("fn_rate_simple")).alias("fn_rate_ratio_distorted_vs_simple"),
                           rate(pl.col("fp_rate_distorted_ok"), pl.col("fp_rate_simple")).alias("fp_rate_ratio_distorted_vs_simple"))
             .sort(["membership", "stratum"]))
piv.write_csv(f"{ANA}/vcfeval_within_stratum.tsv", separator="\t")

# 4. by gene_part_bt and by every in_* annotation flag (autosomes, all dist classes)
rows = [table(auto, ["gene_part_bt"]).rename({"gene_part_bt": "cls"}).with_columns(pl.lit("gene_part_bt").alias("family"))]
for f in [c for c in ann.columns if c.startswith("in_")]:
    sub = auto.filter(pl.col(f).fill_null(False))
    if sub.height < 200:
        continue
    rows.append(sub.select(AGG).with_columns(RATES).with_columns(RATIOS + [pl.lit(f[3:]).alias("cls"), pl.lit("flag").alias("family")]))
by_ann = (pl.concat(rows, how="diagonal").select(["family", "cls"] + [c for c in rows[0].columns if c not in ("family", "cls")])
            .sort(["family", "fn_rate"], descending=[False, True], nulls_last=True))
by_ann.write_csv(f"{ANA}/vcfeval_by_annotation.tsv", separator="\t")

# 5. per-bin FN / FP count distribution, distorted_ok vs simple, among bins carrying truth records / calls
h1 = (auto2.filter(pl.col("n_tp_baseline") + pl.col("n_fn") > 0).with_columns(pl.col("n_fn").clip(0, 10).alias("k"))
           .group_by("dist_class", "k").len().rename({"len": "n_bins"}).with_columns(pl.lit("n_fn_per_bin_with_truth").alias("what")))
h2 = (auto2.filter(pl.col("n_tp") + pl.col("n_fp") > 0).with_columns(pl.col("n_fp").clip(0, 10).alias("k"))
           .group_by("dist_class", "k").len().rename({"len": "n_bins"}).with_columns(pl.lit("n_fp_per_bin_with_calls").alias("what")))
hist = pl.concat([h1, h2]).with_columns((pl.col("n_bins") / pl.col("n_bins").sum().over(["what", "dist_class"])).alias("frac_bins")).sort(["what", "dist_class", "k"])
hist.write_csv(f"{ANA}/vcfeval_perbin_hist.tsv", separator="\t")

# 6. by zygosity x SNV/indel x dist_class, straight from the records (autosomes); rates need the pairs
#    (tp, fp) and (tp_baseline, fn) at the same zygosity, so counts are pivoted by class
allrec = pl.concat([v.select("vcfeval_class", "chrom", "zygosity", "is_snv", "motif", "status") for v in recs.values()])
allrec = (allrec.filter(~pl.col("chrom").is_in(["chrX", "chrY"]))
                .with_columns(pl.when(pl.col("motif").is_null()).then(pl.lit("no_transport_row")).when(pl.col("motif") == "simple").then(pl.lit("simple"))
                                .when(pl.col("status") == "ok").then(pl.lit("distorted_ok")).otherwise(pl.lit("distorted_nosource")).alias("dist_class")))
zc = allrec.group_by("zygosity", "is_snv", "dist_class", "vcfeval_class").len().pivot(values="len", index=["zygosity", "is_snv", "dist_class"], on="vcfeval_class")
for c in CLASSES:
    if c not in zc.columns:
        zc = zc.with_columns(pl.lit(0).alias(c))
zc = (zc.with_columns([pl.col(c).fill_null(0).alias(f"n_{c}") for c in CLASSES]).drop(CLASSES)
        .with_columns(rate(pl.col("n_fp"), pl.col("n_tp") + pl.col("n_fp")).alias("fp_rate"), rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"))
        .sort(["dist_class", "zygosity", "is_snv"]))
zc.write_csv(f"{ANA}/vcfeval_by_zygosity.tsv", separator="\t")

# 7. haplotype concordance of the distortion on truth records (fn + tp_baseline, autosomes): FN rate by whether
#    mat and pat motifs are both / one / neither distorted, within dist_class
tr = pl.concat([recs["fn"].select("vcfeval_class", "chrom", "motif", "status", "mat_motif", "pat_motif"),
                recs["tp_baseline"].select("vcfeval_class", "chrom", "motif", "status", "mat_motif", "pat_motif")])
tr = (tr.filter(~pl.col("chrom").is_in(["chrX", "chrY"]) & pl.col("motif").is_not_null())
        .with_columns(pl.when(pl.col("motif") == "simple").then(pl.lit("simple")).when(pl.col("status") == "ok").then(pl.lit("distorted_ok")).otherwise(pl.lit("distorted_nosource")).alias("dist_class"),
                      ((pl.col("mat_motif").is_not_null() & (pl.col("mat_motif") != "simple")).cast(pl.Int32)
                       + (pl.col("pat_motif").is_not_null() & (pl.col("pat_motif") != "simple")).cast(pl.Int32)).alias("n_hap_distorted")))
hc = (tr.group_by("dist_class", "n_hap_distorted", "vcfeval_class").len().pivot(values="len", index=["dist_class", "n_hap_distorted"], on="vcfeval_class"))
for c in ("fn", "tp_baseline"):
    if c not in hc.columns:
        hc = hc.with_columns(pl.lit(0).alias(c))
hc = (hc.with_columns(pl.col("fn").fill_null(0).alias("n_fn"), pl.col("tp_baseline").fill_null(0).alias("n_tp_baseline")).drop(["fn", "tp_baseline"])
        .with_columns(rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate")).sort(["dist_class", "n_hap_distorted"]))
hc.write_csv(f"{ANA}/vcfeval_hap_concordance.tsv", separator="\t")

# 8. composition: motif x status, universe (autosomes / all) vs every diploid reference bin
comp = (pl.concat([bins.group_by("motif", "status").len().rename({"len": "n_bins"}).with_columns(pl.lit("universe_all").alias("set")),
                   auto.group_by("motif", "status").len().rename({"len": "n_bins"}).with_columns(pl.lit("universe_autosomes").alias("set")),
                   dip_all.group_by("motif", "status").len().rename({"len": "n_bins"}).with_columns(pl.lit("all_diploid_reference_bins").alias("set"))], how="diagonal")
          .pivot(values="n_bins", index=["motif", "status"], on="set").fill_null(0)
          .with_columns(rate(pl.col("universe_all"), pl.col("all_diploid_reference_bins")).alias("frac_of_genome_bins_in_universe")).sort(["motif", "status"]))
comp.write_csv(f"{ANA}/vcfeval_composition.tsv", separator="\t")

with pl.Config(tbl_rows=80, tbl_width_chars=220, float_precision=5):
    print("\n=== by scope x motif x status (all bins) ===")
    print(by_motif.filter(pl.col("conf") == "all").select("scope", "motif", "status", "n_bins", "n_tp", "n_fp", "n_fn", "n_fn_at_fp_pos", "fp_rate", "fn_rate", "fn_rate_missed", "fp_rate_ratio", "fn_rate_ratio", "fn_frac_multiallelic"))
    print("\n=== autosomes, fully confident bins only ===")
    print(by_motif.filter((pl.col("conf") == "conf_bp_1000") & (pl.col("scope") == "autosomes")).select("motif", "status", "n_bins", "fp_rate", "fn_rate", "fn_rate_missed", "fp_rate_ratio", "fn_rate_ratio"))
    print("\n=== within GIAB stratum, distorted_ok vs simple: exact vs bin_touch ===")
    print(piv.select("membership", "stratum", "n_bins_distorted_ok", "n_bins_simple", "n_fn_distorted_ok", "n_fn_simple", "fn_rate_distorted_ok", "fn_rate_simple", "fn_rate_ratio_distorted_vs_simple", "fp_rate_ratio_distorted_vs_simple"))
    print("\n=== by zygosity ===")
    print(zc)
    print("\n=== haplotype concordance ===")
    print(hc)
    print("\n=== composition ===")
    print(comp)
    print("\n=== by metric decile ===")
    print(by_dec.select("metric", "decile_label", "n_bins", "metric_min", "metric_median", "metric_max", "n_fn", "n_fp", "fn_rate", "fn_rate_missed", "fp_rate", "fn_rate_ratio", "fp_rate_ratio"))
    print("\n=== by annotation (top 25 by fn_rate) ===")
    print(by_ann.head(25).select("family", "cls", "n_bins", "n_fn", "n_fp", "fn_rate", "fn_rate_missed", "fp_rate", "fn_rate_ratio", "fp_rate_ratio"))
    print("\n=== per-bin FN/FP count distribution ===")
    print(hist)
