"""Prove the two-sided indicator is a NO-OP on the four bounded metrics.

`pclai_dst.py` now builds its indicator as `|y| >= HI` instead of `y >= HI`. That is the fix
for ref_align_coverage_imbalance, which is a signed log-ratio. It must change NOTHING for the
other four, and the reason it cannot is simply that they are non-negative -- for y >= 0,
|y| == y and the two tests are the same expression.

So the claim reduces to one checkable fact: min(y) >= 0 for each of the four. Check it over
every row of every prep file rather than trusting the metric definitions, because that is the
difference between "should be non-negative" and "is". If any is negative, the two-sided change
alters that metric's results and stage B must be re-run for it too.

Usage: pclai_twosided_verify.py <prep_dir>
"""
import glob
import sys

import polars as pl

PREP = sys.argv[1].rstrip("/")
BOUNDED = ["ref_align_source_leakage", "ref_align_sink_contamination",
           "is_distorted", "is_strong"]
SIGNED = ["ref_align_coverage_imbalance"]
SEX = ["chrX", "chrY"]

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
print(f"{len(files)} prep files\n", flush=True)

lf = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
        .filter(~pl.col("contig").is_in(SEX) | pl.col("contig").is_null())
        .filter(pl.col("cluster").is_not_null() & ~pl.col("is_definitional")))

agg = []
for m in BOUNDED + SIGNED:
    agg += [pl.col(m).min().alias(f"{m}__min"), pl.col(m).max().alias(f"{m}__max"),
            (pl.col(m) < 0).sum().alias(f"{m}__nneg"),
            pl.col(m).is_not_null().sum().alias(f"{m}__n")]
st = lf.select(agg).collect()

print(f"{'metric':34s} {'n':>14s} {'min':>11s} {'max':>11s} {'n(y<0)':>13s}  verdict")
print("-" * 100)
bad = []
for m in BOUNDED + SIGNED:
    mn, mx = st[f"{m}__min"][0], st[f"{m}__max"][0]
    nneg, n = st[f"{m}__nneg"][0], st[f"{m}__n"][0]
    if m in SIGNED:
        verdict = "SIGNED — this is the one the fix is for"
    elif nneg == 0:
        verdict = "non-negative -> |y|>=HI IS y>=HI, no-op"
    else:
        verdict = "!! NEGATIVE VALUES — two-sided CHANGES this metric"
        bad.append(m)
    print(f"{m:34s} {n:>14,} {mn:>11.4f} {mx:>11.4f} {nneg:>13,}  {verdict}")

print()
if bad:
    print("!! Stage B must be re-run for: " + ", ".join(bad))
    raise SystemExit(1)
print("VERIFIED: all four bounded metrics are non-negative over every row, so the two-sided")
print("indicator is provably identical for them and their existing cohort.dst_* tables stand.")
print("Only ref_align_coverage_imbalance needs stage B re-run.")
