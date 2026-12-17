"""Roll up the per-haplotype region subgraphs into ONE edge table and the tidy tables that answer
"does trans-chromosomal read flow at this locus differ by ancestry cluster?" -- distributions
per haplotype and per pCLAI cluster, never a single point value.

Inputs: <parts_dir>/<hap>.parquet from region_subgraph_extract.py; the pCLAI prep files, for each
haplotype's LOCAL ancestry cluster over the region (modal cluster across the region's bins, with
the agreement fraction, so a haplotype whose ancestry switches inside the region is visible).

EMITS (into <out_dir>, overwriting; then the parts dir is removed):
  <tag>.edges.parquet         all haplotypes' classified edges, one file (the subgraph)
  <tag>.haplotypes.tsv        one row per haplotype x side x arm: total bp, bp and fraction per class,
                              MAPQ composition of the other_chrom mass, cluster, cluster_agreement
  <tag>.destinations.tsv      source-side OFF-LOCUS mass (cls = other_chrom | same_chrom_off) by (arm, cls, TargetChrom):
                              per cluster, the number of haplotypes with any flow there and the median/mean fraction
  <tag>.dest_loci.tsv         top destination bins (cls, TargetChrom:TargetStart) by total bp, with the
                              number of haplotypes per cluster that send mass there
  <tag>.dest_intervals.tsv    the same with consecutive bins merged; n_hap per cluster = DISTINCT haplotypes
  <tag>.along_region.tsv      per reference bin of the region (the source bin's mate), per cluster: mean fraction
                              of that bin's source mass that leaves the chromosome (oc), stays on the chromosome
                              but off the locus (so), and either (off)
  <tag>.origins.tsv           sink-side imported mass (other_chrom_import | same_chrom_import) by origin chromosome
  <tag>.origin_loci.tsv       ... and by origin bin (the origin's own primary mate), haplotypes per cluster
  <tag>.by_cluster.tsv        per cluster x side x arm x class: n haplotypes, pooled fraction, and
                              the per-haplotype fraction quantiles
The other_chrom-only columns the IQCK case was read from (2026-09-09) are unchanged; the same_chrom_off / import
columns and the two new tables were added 2026-09-12 for SORD, whose paralog SORD2P sits 140 kb away on chr15.

Usage: region_subgraph_rollup.py <parts_dir> <pclai_dir> <out_dir> <tag> --region chr16:19645000-19930000
"""
import glob
import os
import re
import shutil
import sys

import polars as pl

PARTS, PCLAI, OUT, TAG = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/"), sys.argv[3].rstrip("/"), sys.argv[4]
REGION = sys.argv[sys.argv.index("--region") + 1]
m = re.fullmatch(r"(\w+):(\d+)-(\d+)", REGION)
CHROM, LO, HI = m.group(1), int(m.group(2)), int(m.group(3))
os.makedirs(OUT, exist_ok=True)
MQ = ["Mapq0", "MapqLow", "MapqMid", "MapqHigh"]
CLS_SRC = ["on_locus", "same_chrom_off", "other_chrom", "unaligned"]
CLS_SINK = ["expected", "same_chrom_import", "other_chrom_import", "no_synteny"]

files = sorted(glob.glob(f"{PARTS}/*.parquet"))
if not files:
    raise SystemExit(f"no parts in {PARTS}")
edges = pl.concat([pl.read_parquet(f) for f in files], how="vertical_relaxed")
haps = sorted(edges["assembly"].unique().to_list())
print(f"{len(files)} part files -> {edges.height:,} edges over {len(haps)} haplotypes", flush=True)
edges.write_parquet(f"{OUT}/{TAG}.edges.parquet")
print(f"-> {OUT}/{TAG}.edges.parquet", flush=True)

# ---------------------------------------------------------------- cluster at the locus, per haplotype
pf = [f"{PCLAI}/{h}.pclai_metrics.parquet" for h in haps]
pf = [f for f in pf if os.path.exists(f)]
cl = (pl.concat([pl.scan_parquet(f) for f in pf], how="vertical_relaxed")
        .filter((pl.col("contig") == CHROM) & (pl.col("start") >= LO) & (pl.col("start") < HI)
                & pl.col("cluster").is_not_null())
        .group_by("assembly", "cluster").agg(pl.len().alias("n_bins")).collect())
tot = cl.group_by("assembly").agg(pl.col("n_bins").sum().alias("n_called"))
mode = (cl.sort(["assembly", "n_bins"], descending=[False, True]).group_by("assembly", maintain_order=True)
          .agg(pl.col("cluster").first(), pl.col("n_bins").first().alias("n_mode"))
          .join(tot, on="assembly")
          .with_columns((pl.col("n_mode") / pl.col("n_called")).alias("cluster_agreement")))
missing = sorted(set(haps) - set(mode["assembly"].to_list()))
print(f"cluster at the locus: {mode.height} haplotypes called; {len(missing)} without a pCLAI call in the region"
      + (f" ({', '.join(missing[:6])}{'...' if len(missing) > 6 else ''})" if missing else ""), flush=True)
print(mode.group_by("cluster").agg(pl.len().alias("haplotypes"),
                                   pl.col("cluster_agreement").median().alias("median_agreement"),
                                   (pl.col("cluster_agreement") < 1).sum().alias("n_switching")).sort("cluster"))

# ---------------------------------------------------------------- per haplotype x side x arm
key = ["assembly", "side", "arm"]
tot_e = edges.group_by(key).agg(pl.col("Count").sum().alias("total_bp"))
bycls = (edges.group_by(key + ["cls"]).agg(pl.col("Count").sum().alias("bp"))
              .join(tot_e, on=key).with_columns((pl.col("bp") / pl.col("total_bp")).alias("frac")))
wide = (bycls.pivot(values=["bp", "frac"], index=key, on="cls", aggregate_function="first")
             .join(tot_e, on=key))
oc = (edges.filter(pl.col("cls").is_in(["other_chrom", "other_chrom_import"]))
           .group_by(key).agg(*[pl.col(c).sum().alias(f"oc_{c}") for c in MQ], pl.col("Count").sum().alias("oc_bp")))
for c in MQ:
    oc = oc.with_columns((pl.col(f"oc_{c}") / pl.col("oc_bp")).alias(f"oc_{c}_frac"))
# same-chromosome off-locus mass gets the same treatment: an intra-chromosomal paralog (SORD -> SORD2P, 140 kb
# apart on chr15) is same_chrom_off, invisible to the other_chrom columns the IQCK case was read from
so = (edges.filter(pl.col("cls").is_in(["same_chrom_off", "same_chrom_import"]))
           .group_by(key).agg(*[pl.col(c).sum().alias(f"so_{c}") for c in MQ], pl.col("Count").sum().alias("so_bp")))
for c in MQ:
    so = so.with_columns((pl.col(f"so_{c}") / pl.col("so_bp")).alias(f"so_{c}_frac"))
hap = (wide.join(oc, on=key, how="left").join(so, on=key, how="left")
           .join(mode.select("assembly", "cluster", "cluster_agreement"), on="assembly", how="left").sort(key))
# off_locus = other_chrom + same_chrom_off (source side); import = other_chrom_import + same_chrom_import (sink side).
# The pivot only makes a column for a class that occurs somewhere, so an absent class counts as 0 here.
for a, b, n in (("frac_other_chrom", "frac_same_chrom_off", "frac_off_locus"), ("bp_other_chrom", "bp_same_chrom_off", "bp_off_locus"),
                ("frac_other_chrom_import", "frac_same_chrom_import", "frac_import"), ("bp_other_chrom_import", "bp_same_chrom_import", "bp_import")):
    parts_ = [pl.col(c).fill_null(0) for c in (a, b) if c in hap.columns]
    hap = hap.with_columns((pl.sum_horizontal(parts_) if parts_ else pl.lit(0.0)).alias(n))
hap.write_csv(f"{OUT}/{TAG}.haplotypes.tsv", separator="\t")
print(f"-> {OUT}/{TAG}.haplotypes.tsv   {hap.height:,} rows", flush=True)

# ---------------------------------------------------------------- per cluster distributions
fr = bycls.join(mode.select("assembly", "cluster"), on="assembly", how="left")
# make sure every (hap, side, arm, cls) has a row, fraction 0 where absent, so quantiles are honest
grid = (tot_e.select(key).join(pl.DataFrame({"cls": CLS_SRC + CLS_SINK}), how="cross"))
fr_full = (grid.join(fr.select(key + ["cls", "bp", "frac"]), on=key + ["cls"], how="left")
               .with_columns(pl.col("bp").fill_null(0), pl.col("frac").fill_null(0.0))
               .join(tot_e, on=key).join(mode.select("assembly", "cluster"), on="assembly", how="left")
               .filter(((pl.col("side") == "source") & pl.col("cls").is_in(CLS_SRC))
                       | ((pl.col("side") == "sink") & pl.col("cls").is_in(CLS_SINK))))
byc = (fr_full.group_by("cluster", "side", "arm", "cls")
              .agg(pl.len().alias("n_hap"), (pl.col("frac") > 0).sum().alias("n_hap_nonzero"),
                   (pl.col("bp").sum() / pl.col("total_bp").sum()).alias("pooled_frac"),
                   pl.col("frac").quantile(0.10).alias("q10"), pl.col("frac").quantile(0.25).alias("q25"),
                   pl.col("frac").median().alias("q50"), pl.col("frac").quantile(0.75).alias("q75"),
                   pl.col("frac").quantile(0.90).alias("q90"), pl.col("frac").max().alias("max"))
              .sort(["side", "arm", "cls", "cluster"]))
byc.write_csv(f"{OUT}/{TAG}.by_cluster.tsv", separator="\t")
print(f"-> {OUT}/{TAG}.by_cluster.tsv", flush=True)
with pl.Config(tbl_rows=60, tbl_width_chars=190, float_precision=4):
    print("\nSOURCE side, fraction of the region's source mass per class, per cluster (haplotype quantiles):")
    print(byc.filter((pl.col("side") == "source") & pl.col("cls").is_in(["other_chrom", "same_chrom_off"]))
             .select("arm", "cls", "cluster", "n_hap", "n_hap_nonzero", "pooled_frac", "q25", "q50", "q75", "q90", "max"))
    print("\nSINK side imports, per cluster:")
    print(byc.filter((pl.col("side") == "sink") & pl.col("cls").is_in(["other_chrom_import", "same_chrom_import"]))
             .select("cls", "cluster", "n_hap", "n_hap_nonzero", "pooled_frac", "q50", "q90", "max"))

# ---------------------------------------------------------------- where does the off-locus mass go / come from
# OFF = both off-locus classes; a `cls` column keeps them apart in every destination table
OFF = ["other_chrom", "same_chrom_off"]
src_tot = tot_e.filter(pl.col("side") == "source").select("assembly", "arm", "total_bp")
dest = (edges.filter((pl.col("side") == "source") & pl.col("cls").is_in(OFF))
             .group_by("assembly", "arm", "cls", "TargetChrom").agg(pl.col("Count").sum().alias("bp"))
             .join(src_tot, on=["assembly", "arm"]).with_columns((pl.col("bp") / pl.col("total_bp")).alias("frac"))
             .join(mode.select("assembly", "cluster"), on="assembly", how="left"))
nh = mode.group_by("cluster").agg(pl.len().alias("n_hap_cluster"))
dest_c = (dest.group_by("arm", "cls", "TargetChrom", "cluster")
              .agg(pl.len().alias("n_hap_with_flow"), pl.col("frac").median().alias("median_frac_when_present"),
                   pl.col("frac").mean().alias("mean_frac_when_present"), pl.col("bp").sum().alias("bp"))
              .join(nh, on="cluster", how="left")
              .with_columns((pl.col("n_hap_with_flow") / pl.col("n_hap_cluster")).alias("share_of_cluster"))
              .sort(["arm", "bp"], descending=[False, True]))
dest_c.write_csv(f"{OUT}/{TAG}.destinations.tsv", separator="\t")
with pl.Config(tbl_rows=40, tbl_width_chars=190, float_precision=4):
    print("\nOFF-LOCUS destinations (source side, other_chrom and same_chrom_off): haplotypes with any flow there, per cluster:")
    print(dest_c.filter(pl.col("arm") == "donor2ref").head(24))

LK = ["arm", "cls", "TargetChrom", "TargetStart"]
loci = (edges.filter((pl.col("side") == "source") & pl.col("cls").is_in(OFF))
             .join(mode.select("assembly", "cluster"), on="assembly", how="left")
             .group_by(*LK, "cluster")
             .agg(pl.col("Count").sum().alias("bp"), pl.col("assembly").n_unique().alias("n_hap"))
             .join(nh, on="cluster", how="left"))
loci_w = (loci.pivot(values="n_hap", index=LK, on="cluster", aggregate_function="first")
              .join(loci.group_by(LK).agg(pl.col("bp").sum().alias("total_bp"), pl.col("n_hap").sum().alias("n_hap_total")), on=LK)
              .sort(["arm", "total_bp"], descending=[False, True]))
loci_w.write_csv(f"{OUT}/{TAG}.dest_loci.tsv", separator="\t")
with pl.Config(tbl_rows=30, tbl_width_chars=190):
    print("\nTop destination BINS (donor2ref), haplotypes per cluster sending mass there:")
    print(loci_w.filter(pl.col("arm") == "donor2ref").head(20))

# consecutive destination bins merged into intervals (the by-hand step of the IQCK write-up); n_hap per cluster is the
# number of DISTINCT haplotypes sending mass anywhere in the interval, so it is not a sum over bins
iv = (loci_w.select(LK).sort(LK)
            .with_columns(((pl.col("arm") != pl.col("arm").shift(1)) | (pl.col("cls") != pl.col("cls").shift(1))
                           | (pl.col("TargetChrom") != pl.col("TargetChrom").shift(1))
                           | (pl.col("TargetStart") != pl.col("TargetStart").shift(1) + 1000)).fill_null(True).cum_sum().alias("interval_id")))
ie = (edges.filter((pl.col("side") == "source") & pl.col("cls").is_in(OFF))
           .join(iv, on=LK, how="inner").join(mode.select("assembly", "cluster"), on="assembly", how="left"))
IK = ["arm", "cls", "TargetChrom", "interval_id"]
ivs = (ie.group_by(IK).agg(pl.col("TargetStart").min().alias("start"), (pl.col("TargetStart").max() + 1000).alias("end"),
                           pl.col("TargetStart").n_unique().alias("n_bins"), pl.col("Count").sum().alias("total_bp"),
                           pl.col("assembly").n_unique().alias("n_hap_total"))
         .join(ie.group_by(*IK, "cluster").agg(pl.col("assembly").n_unique().alias("n_hap"))
                 .pivot(values="n_hap", index=IK, on="cluster", aggregate_function="first"), on=IK, how="left")
         .drop("interval_id").sort(["arm", "total_bp"], descending=[False, True]))
ivs.write_csv(f"{OUT}/{TAG}.dest_intervals.tsv", separator="\t")
with pl.Config(tbl_rows=30, tbl_width_chars=190):
    print("\nDestination INTERVALS (donor2ref; consecutive bins merged), distinct haplotypes per cluster:")
    print(ivs.filter(pl.col("arm") == "donor2ref").head(20))

# ---------------------------------------------------------------- along the region: which bins leak, per cluster
al = (edges.filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref") & pl.col("mate_start").is_not_null())
           .join(mode.select("assembly", "cluster"), on="assembly", how="left")
           .with_columns(((pl.col("mate_start") // 1000) * 1000).alias("ref_bin"))
           .group_by("assembly", "cluster", "ref_bin")
           .agg(pl.col("Count").sum().alias("bp"), pl.col("Count").filter(pl.col("cls") == "other_chrom").sum().alias("oc_bp"),
                pl.col("Count").filter(pl.col("cls") == "same_chrom_off").sum().alias("so_bp"))
           .with_columns((pl.col("oc_bp") / pl.col("bp")).alias("oc_frac"), (pl.col("so_bp") / pl.col("bp")).alias("so_frac"),
                         ((pl.col("oc_bp") + pl.col("so_bp")) / pl.col("bp")).alias("off_frac")))
al_c = (al.group_by("cluster", "ref_bin").agg(pl.len().alias("n_hap"), pl.col("oc_frac").mean().alias("mean_oc_frac"),
                                             pl.col("oc_frac").median().alias("median_oc_frac"),
                                             (pl.col("oc_frac") > 0).sum().alias("n_hap_leaking"),
                                             pl.col("so_frac").mean().alias("mean_so_frac"), pl.col("so_frac").median().alias("median_so_frac"),
                                             (pl.col("so_frac") > 0).sum().alias("n_hap_so"),
                                             pl.col("off_frac").mean().alias("mean_off_frac"), pl.col("off_frac").median().alias("median_off_frac"),
                                             (pl.col("off_frac") > 0).sum().alias("n_hap_off"))
          .sort(["ref_bin", "cluster"]))
al_c.write_csv(f"{OUT}/{TAG}.along_region.tsv", separator="\t")
print(f"-> {OUT}/{TAG}.along_region.tsv", flush=True)

IMP = ["other_chrom_import", "same_chrom_import"]
imp = edges.filter((pl.col("side") == "sink") & pl.col("cls").is_in(IMP)).join(mode.select("assembly", "cluster"), on="assembly", how="left")
org = (imp.group_by("cls", "mate_chrom", "cluster").agg(pl.col("Count").sum().alias("bp"), pl.col("assembly").n_unique().alias("n_hap"))
          .join(nh, on="cluster", how="left").sort("bp", descending=True))
org.write_csv(f"{OUT}/{TAG}.origins.tsv", separator="\t")
# origin BINS of the imported mass (the origin bin's own primary mate), distinct haplotypes per cluster -- who flows IN
OK_ = ["cls", "mate_chrom", "mate_start"]
orl = imp.group_by(*OK_, "cluster").agg(pl.col("Count").sum().alias("bp"), pl.col("assembly").n_unique().alias("n_hap"))
orl_w = (orl.pivot(values="n_hap", index=OK_, on="cluster", aggregate_function="first")
            .join(orl.group_by(OK_).agg(pl.col("bp").sum().alias("total_bp"), pl.col("n_hap").sum().alias("n_hap_total")), on=OK_)
            .sort("total_bp", descending=True))
orl_w.write_csv(f"{OUT}/{TAG}.origin_loci.tsv", separator="\t")
with pl.Config(tbl_rows=20, tbl_width_chars=190):
    print("\nTop ORIGIN bins of imported mass (sink side; the origin bin's own primary mate), haplotypes per cluster:")
    print(orl_w.head(15))

# MAPQ composition of the off-locus mass, per class and cluster (pooled)
mq = (edges.filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref") & pl.col("cls").is_in(OFF))
           .join(mode.select("assembly", "cluster"), on="assembly", how="left")
           .group_by("cls", "cluster").agg(pl.col("Count").sum().alias("bp"), *[pl.col(c).sum() for c in MQ]))
for c in MQ:
    mq = mq.with_columns((pl.col(c) / pl.col("bp")).alias(f"{c}_frac"))
with pl.Config(tbl_width_chars=160, float_precision=3, tbl_rows=20):
    print("\nMAPQ composition of the off-locus source mass (donor2ref), pooled per class and cluster:")
    print(mq.select("cls", "cluster", "bp", *[f"{c}_frac" for c in MQ]).sort("cls", "cluster"))

shutil.rmtree(PARTS)
print(f"\nremoved {PARTS} (all parts are in {TAG}.edges.parquet)")
