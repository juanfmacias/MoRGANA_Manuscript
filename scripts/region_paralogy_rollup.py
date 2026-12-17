"""Roll up region_paralogy_extract.py parts: per haplotype, what its assembly carries at the locus (A)
and at the paralog (B) according to the synteny edges, joined to the read-flow result and the pCLAI
cluster, so the read-flow difference can be set against the assembly difference.

Per haplotype:
  n_bins_A, prim_bp_A        donor bins primary-mated into A and their aligned bp (the A copy)
  n_bins_B, prim_bp_B        donor bins primary-mated into B (does the assembly carry the B copy?)
  sec_bp_A_to_B, sec_bp_B_to_A   secondary alignment between the two copies
  flipped                    donor bins near the A copy whose PRIMARY mate is in B
  donor_chrom_B              which donor chromosome the B-mated bins sit on
joined to: cluster (from <tag>.haplotypes.tsv of the subgraph roll-up), frac_other_chrom (donor2ref,
source side) = the read-flow leak.

EMITS <out_dir>/<tag>.paralogy.parquet (all edges), <tag>.paralogy.haplotypes.tsv, <tag>.paralogy.by_cluster.tsv
Usage: region_paralogy_rollup.py <parts_dir> <out_dir> <tag> [--leak-col frac_other_chrom]
  --leak-col   the read-flow leak column of <tag>.haplotypes.tsv: frac_other_chrom for a paralog on another chromosome
               (IQCK), frac_same_chrom_off / frac_off_locus for one on the same chromosome (SORD -> SORD2P, 2026-09-12);
               the MAPQ mix columns follow it (oc_* for other_chrom, so_* for same_chrom)
"""
import glob
import os
import shutil
import sys

import polars as pl

PARTS, OUT, TAG = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/"), sys.argv[3]
LEAK_COL = sys.argv[sys.argv.index("--leak-col") + 1] if "--leak-col" in sys.argv else "frac_other_chrom"
MQP = "so" if "same_chrom" in LEAK_COL else "oc"
files = sorted(glob.glob(f"{PARTS}/*.parquet"))
e = pl.concat([pl.read_parquet(f) for f in files], how="vertical_relaxed")
print(f"{len(files)} parts -> {e.height:,} synteny rows over {e['assembly'].n_unique()} haplotypes", flush=True)
e.write_parquet(f"{OUT}/{TAG}.paralogy.parquet")

prim = pl.col("syn_class") == "primary"
per = (e.group_by("assembly").agg(
    pl.col("DonorStart").filter((pl.col("set") == "A") & prim & pl.col("in_A")).n_unique().alias("n_bins_A"),
    pl.col("aligned_bp").filter((pl.col("set") == "A") & prim & pl.col("in_A")).sum().alias("prim_bp_A"),
    pl.col("DonorStart").filter((pl.col("set") == "B") & prim & pl.col("in_B")).n_unique().alias("n_bins_B"),
    pl.col("aligned_bp").filter((pl.col("set") == "B") & prim & pl.col("in_B")).sum().alias("prim_bp_B"),
    pl.col("aligned_bp").filter((pl.col("set") == "A") & ~prim & pl.col("in_B")).sum().alias("sec_bp_A_to_B"),
    pl.col("aligned_bp").filter((pl.col("set") == "B") & ~prim & pl.col("in_A")).sum().alias("sec_bp_B_to_A"),
    pl.col("aligned_bp").filter((pl.col("set") == "A") & ~prim).sum().alias("sec_bp_A_any"),
    pl.col("DonorChrom").filter((pl.col("set") == "B") & prim & pl.col("in_B")).unique().sort().alias("donor_chrom_B"),
    pl.col("DonorChrom").filter((pl.col("set") == "A") & prim & pl.col("in_A")).unique().sort().alias("donor_chrom_A"))
    .with_columns(pl.col("donor_chrom_B").list.join("|"), pl.col("donor_chrom_A").list.join("|"),
                  (pl.col("prim_bp_A") / pl.col("n_bins_A").clip(1)).alias("bp_per_bin_A")))

hap = pl.read_csv(f"{OUT}/{TAG}.haplotypes.tsv", separator="\t")
leak = (hap.filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref"))
           .select("assembly", "cluster", "cluster_agreement", pl.col(LEAK_COL).fill_null(0.0).alias("leak_frac"),
                   pl.col(f"{MQP}_Mapq0_frac").alias("leak_mapq0_frac"), pl.col(f"{MQP}_MapqMid_frac").alias("leak_mapqmid_frac")))
print(f"leak column {LEAK_COL} (MAPQ mix from {MQP}_*)", flush=True)
per = per.join(leak, on="assembly", how="left").sort(["cluster", "leak_frac"], descending=[False, True])
per.write_csv(f"{OUT}/{TAG}.paralogy.haplotypes.tsv", separator="\t")
print(f"-> {OUT}/{TAG}.paralogy.haplotypes.tsv   {per.height} haplotypes", flush=True)

def q(c, p):
    return pl.col(c).quantile(p).alias(f"{c}_q{int(p*100)}")

byc = (per.group_by("cluster").agg(
    pl.len().alias("n_hap"),
    pl.col("n_bins_B").median().alias("n_bins_B_q50"), (pl.col("n_bins_B") >= 10).sum().alias("n_hap_with_B_copy"),
    (pl.col("n_bins_B") <= 2).sum().alias("n_hap_without_B_copy"),
    pl.col("n_bins_A").median().alias("n_bins_A_q50"), pl.col("bp_per_bin_A").median().alias("bp_per_bin_A_q50"),
    (pl.col("sec_bp_A_to_B") > 0).sum().alias("n_hap_A_secondary_to_B"), pl.col("sec_bp_A_to_B").median().alias("sec_bp_A_to_B_q50"),
    pl.col("leak_frac").median().alias("leak_q50"))
    .sort("cluster"))
byc.write_csv(f"{OUT}/{TAG}.paralogy.by_cluster.tsv", separator="\t")
with pl.Config(tbl_rows=30, tbl_width_chars=200, float_precision=4):
    print("\nper cluster: does the assembly carry the B (paralog) copy, and how does that sit with the leak?")
    print(byc)
    print("\nleak fraction by cluster x B-copy status (n_bins_B >= 10 = carries it; <= 2 = lacks it):")
    print(per.with_columns(pl.when(pl.col("n_bins_B") >= 10).then(pl.lit("carries_B")).when(pl.col("n_bins_B") <= 2)
                             .then(pl.lit("lacks_B")).otherwise(pl.lit("partial_B")).alias("B_status"))
             .group_by("cluster", "B_status").agg(pl.len().alias("n_hap"), pl.col("leak_frac").median().alias("leak_q50"),
                                                  pl.col("leak_frac").quantile(0.25).alias("leak_q25"),
                                                  pl.col("leak_frac").quantile(0.75).alias("leak_q75"),
                                                  pl.col("bp_per_bin_A").median().alias("bp_per_bin_A_q50"),
                                                  pl.col("donor_chrom_B").first().alias("donor_chrom_B_example"))
             .sort(["cluster", "B_status"]))
    print("\nleak fraction quantiles vs n_bins_B (all clusters pooled):")
    print(per.group_by("n_bins_B").agg(pl.len().alias("n_hap"), pl.col("leak_frac").median().alias("leak_q50"),
                                       pl.col("leak_frac").quantile(0.9).alias("leak_q90")).sort("n_bins_B"))
    print("\nhaplotypes with a FLIPPED primary mate or a partial B copy (3..9 bins):")
    print(per.filter((pl.col("n_bins_B") > 2) & (pl.col("n_bins_B") < 10)).select("assembly", "cluster", "n_bins_A", "n_bins_B", "donor_chrom_B", "leak_frac").head(20))
shutil.rmtree(PARTS)
print(f"removed {PARTS}")
