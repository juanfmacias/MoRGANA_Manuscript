"""Which haplotypes are distorted inside a GRCh38 region, from the D_ST prep files.

Per haplotype over the region's 1 kb bins: how many bins are called (have a pCLAI window), how many
are distorted (motif != simple) and strong, the max source leakage / sink contamination /
|coverage imbalance|, the first and last distorted bin, and the haplotype's modal pCLAI cluster
over the region. One row per haplotype, sorted by distorted bins; a second table folds the two
haplotypes of a donor together. Nothing is thresholded beyond the indicators the tables already
carry.

Usage: region_haplotype_distortion.py <pclai_dir> <out_prefix> --region chr16:19645000-19930000
"""
import glob
import re
import sys

import polars as pl

PCLAI, OUT = sys.argv[1].rstrip("/"), sys.argv[2]
REGION = sys.argv[sys.argv.index("--region") + 1]
m = re.fullmatch(r"(\w+):(\d+)-(\d+)", REGION)
CHROM, LO, HI = m.group(1), int(m.group(2)), int(m.group(3))

files = sorted(glob.glob(f"{PCLAI}/*.pclai_metrics.parquet"))
d = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
       .filter((pl.col("contig") == CHROM) & (pl.col("start") >= LO) & (pl.col("start") < HI))
       .select("assembly", "start", "cluster", "is_distorted", "is_strong",
               "ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance")
       .collect())
print(f"{len(files)} haplotypes; {d.height:,} (haplotype, bin) rows in {REGION}", flush=True)

mode = (d.filter(pl.col("cluster").is_not_null()).group_by("assembly", "cluster").agg(pl.len().alias("n"))
          .sort(["assembly", "n"], descending=[False, True]).group_by("assembly", maintain_order=True)
          .agg(pl.col("cluster").first(), (pl.col("n").first() / pl.col("n").sum()).alias("cluster_agreement")))
per = (d.group_by("assembly")
         .agg(pl.len().alias("n_bins"), pl.col("cluster").is_not_null().sum().alias("n_called"),
              pl.col("is_distorted").sum().alias("n_distorted"), pl.col("is_strong").sum().alias("n_strong"),
              pl.col("ref_align_source_leakage").max().alias("max_leakage"),
              pl.col("ref_align_sink_contamination").max().alias("max_contamination"),
              pl.col("ref_align_coverage_imbalance").abs().max().alias("max_abs_cov"),
              pl.col("start").filter(pl.col("is_distorted") == 1).min().alias("first_distorted"),
              pl.col("start").filter(pl.col("is_distorted") == 1).max().alias("last_distorted"),
              (pl.col("ref_align_source_leakage") >= 0.5).sum().alias("n_bins_leak_ge_0.5"))
         .join(mode, on="assembly", how="left")
         .with_columns(pl.col("assembly").str.replace(r"_(hap[12]|mat|pat)$", "").alias("donor"),
                       pl.col("assembly").str.extract(r"_(hap[12]|mat|pat)$", 1).alias("haplotype"))
         .sort(["n_distorted", "max_leakage"], descending=[True, True]))
per.write_csv(f"{OUT}.distortion.haplotypes.tsv", separator="\t")
donor = (per.group_by("donor")
            .agg(pl.len().alias("haplotypes"), pl.col("n_distorted").sum().alias("distorted_bins_both"),
                 (pl.col("n_distorted") > 0).sum().alias("haps_distorted"),
                 pl.col("n_strong").sum().alias("strong_bins_both"), pl.col("max_leakage").max().alias("max_leakage"),
                 pl.col("cluster").unique().sort().alias("clusters"))
            .with_columns(pl.col("clusters").list.join("|"))
            .sort(["distorted_bins_both", "max_leakage"], descending=[True, True]))
donor.write_csv(f"{OUT}.distortion.donors.tsv", separator="\t")
print(f"-> {OUT}.distortion.haplotypes.tsv ({per.height} haplotypes)   -> {OUT}.distortion.donors.tsv ({donor.height} donors)")

n_any = per.filter(pl.col("n_distorted") > 0).height
print(f"\nhaplotypes with >= 1 distorted bin in the region: {n_any} of {per.height}; "
      f"with >= 1 strong bin: {per.filter(pl.col('n_strong') > 0).height}; "
      f"with leakage >= 0.5 somewhere: {per.filter(pl.col('n_bins_leak_ge_0.5') > 0).height}")
print("\ndistorted-bin count per haplotype, by cluster (n_distorted quantiles):")
with pl.Config(tbl_rows=20, tbl_width_chars=170, float_precision=3):
    print(per.group_by("cluster").agg(pl.len().alias("n_hap"), (pl.col("n_distorted") > 0).sum().alias("n_hap_distorted"),
                                      pl.col("n_distorted").median().alias("q50"), pl.col("n_distorted").quantile(0.9).alias("q90"),
                                      pl.col("n_distorted").max().alias("max"), pl.col("max_leakage").median().alias("median_max_leak"))
             .sort("cluster"))
    print("\nTOP 40 haplotypes by distorted bins:")
    print(per.select("assembly", "cluster", "cluster_agreement", "n_called", "n_distorted", "n_strong",
                     "max_leakage", "max_contamination", "first_distorted", "last_distorted").head(40))
    print("\nTOP 30 donors (both haplotypes folded):")
    print(donor.head(30))
