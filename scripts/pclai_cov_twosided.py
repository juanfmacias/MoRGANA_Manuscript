"""How much of coverage imbalance does a one-sided `--hi 0.5` indicator miss?

`ref_align_coverage_imbalance` is log2((Observed+pc)/(Expected+pc)): symmetric about 0,
positive = absorption, negative = depletion. `pclai_dst.py` builds its indicator as
`y >= HI`, which on a log-ratio catches ONLY the absorption tail. Depletion -- observed
below expected, which is the reference failing to collect the reads it should -- cannot
raise that indicator no matter how severe.

That affects `dst_presence` and `invariance_presence` for this metric ONLY. `dst_value`
partitions the raw log-ratio and is unaffected: variance partitioning is defined for any
real-valued quantity, sign and bounds are irrelevant.

This measures the size of the blind spot instead of asserting it: the two-sided
distribution over all (haplotype, bin) observations, and what each rule catches.

Usage: pclai_cov_twosided.py <prep_dir> [--hi 0.5]
"""
import glob
import sys

import polars as pl

PREP = sys.argv[1].rstrip("/")
HI = float(sys.argv[sys.argv.index("--hi") + 1]) if "--hi" in sys.argv else 0.5
M = "ref_align_coverage_imbalance"
SEX = ["chrX", "chrY"]

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
print(f"{len(files)} haplotypes; metric = {M}; hi = {HI}\n", flush=True)

lf = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
        .filter(~pl.col("contig").is_in(SEX) | pl.col("contig").is_null())
        .filter(pl.col("cluster").is_not_null() & pl.col(M).is_not_null()
                & ~pl.col("is_definitional"))
        .select(pl.col(M).alias("y")))

st = lf.select(
    pl.len().alias("n"),
    pl.col("y").mean().alias("mean"), pl.col("y").median().alias("median"),
    pl.col("y").quantile(0.001).alias("p0.1"), pl.col("y").quantile(0.01).alias("p1"),
    pl.col("y").quantile(0.10).alias("p10"), pl.col("y").quantile(0.90).alias("p90"),
    pl.col("y").quantile(0.99).alias("p99"), pl.col("y").quantile(0.999).alias("p99.9"),
    pl.col("y").min().alias("min"), pl.col("y").max().alias("max"),
    (pl.col("y") < 0).sum().alias("n_neg"), (pl.col("y") > 0).sum().alias("n_pos"),
    (pl.col("y") >= HI).sum().alias("n_ge_hi"),
    (pl.col("y") <= -HI).sum().alias("n_le_neg_hi"),
    (pl.col("y").abs() >= HI).sum().alias("n_abs_ge_hi"),
).collect()

n = st["n"][0]
print(f"{n:,} (haplotype, bin) observations, autosomes, ancestry-called, non-definitional\n")
print("two-sided distribution of the log2 ratio")
for k in ("min", "p0.1", "p1", "p10", "median", "mean", "p90", "p99", "p99.9", "max"):
    print(f"  {k:>7s}  {st[k][0]:+9.4f}   = {2**st[k][0]:9.3f}x expected")

neg, pos = st["n_neg"][0], st["n_pos"][0]
ge, le, ab = st["n_ge_hi"][0], st["n_le_neg_hi"][0], st["n_abs_ge_hi"][0]
print(f"\nsign:      below expectation {neg:>13,} ({100*neg/n:5.2f}%)"
      f"      above {pos:>13,} ({100*pos/n:5.2f}%)")
print(f"\nwhat each rule flags as 'distorted':")
print(f"  y >= {HI}      (what pclai_dst.py does)   {ge:>13,}  ({100*ge/n:6.3f}%)  absorption only")
print(f"  y <= -{HI}     (depletion, currently invisible) {le:>13,}  ({100*le/n:6.3f}%)")
print(f"  |y| >= {HI}    (two-sided)                {ab:>13,}  ({100*ab/n:6.3f}%)")
if ge:
    print(f"\nthe one-sided rule misses {le:,} observations that are as far from expectation")
    print(f"as the {ge:,} it catches -- a factor of {le/ge:.2f} on the flagged set.")
print("\ndst_value is unaffected by any of this; it partitions the raw log-ratio.")
