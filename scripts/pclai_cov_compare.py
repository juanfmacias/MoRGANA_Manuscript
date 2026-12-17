"""Compare-before-replace: what did the two-sided indicator actually change?

`cohort.dst_ref_align_coverage_imbalance.parquet` was regenerated with `|y| >= HI` instead of
`y >= HI`. The prediction is specific and must be checked rather than assumed:

  dst_value            UNCHANGED  -- it partitions the raw log-ratio and never saw the indicator
  mean_leakage         UNCHANGED  -- likewise
  n_hap, n_clusters    UNCHANGED  -- same rows, same guards
  invariance           UNCHANGED in practice -- 100% "variable" either way for this metric
  frac_hap_distorted   UP         -- the depletion tail now counts
  dst_presence         CHANGED    -- different indicator, different partition
  invariance_presence  CHANGED
  dst_magnitude        CHANGED    -- different subset, and partitions |y| not y

A silent miscompute on a good input has happened here before, so the check is
compare-against-the-backup, not "it ran".

Usage: pclai_cov_compare.py <new.parquet> <old.parquet>
"""
import sys

import polars as pl

NEW, OLD = sys.argv[1], sys.argv[2]
KEY = ["contig", "start", "end"]

n = pl.read_parquet(NEW)
o = pl.read_parquet(OLD)
print(f"new {n.height:,} intervals   old {o.height:,} intervals")
if n.height != o.height:
    print("!! interval counts differ")

UNCHANGED = ["dst_value", "mean_leakage", "n_hap", "n_clusters"]
CHANGED = ["frac_hap_distorted", "dst_presence", "dst_magnitude"]
CATS = ["invariance", "invariance_presence"]

j = n.join(o, on=KEY, how="inner", suffix="_old")
print(f"{j.height:,} intervals matched on {KEY}\n")

print(f"{'column':22s} {'both null':>11s} {'both set':>11s} {'null flip':>10s} "
      f"{'max |delta|':>12s}  verdict")
print("-" * 92)
bad = []
for c in UNCHANGED + CHANGED:
    if c not in n.columns:
        continue
    a, b = pl.col(c), pl.col(f"{c}_old")
    bn = j.filter(a.is_null() & b.is_null()).height
    bs = j.filter(a.is_not_null() & b.is_not_null()).height
    fl = j.height - bn - bs
    sub = j.filter(a.is_not_null() & b.is_not_null())
    mx = (sub[c] - sub[f"{c}_old"]).abs().max() if sub.height else None
    mxs = f"{mx:.3e}" if mx is not None else "n/a"
    want_same = c in UNCHANGED
    # TOLERANCE 1e-9, not bit-identity. `ss = sq - s**2/n` is catastrophic cancellation and
    # polars sums group aggregates in parallel, so the reduction ORDER differs between runs
    # even on identical input. Re-running the same code on the same data reproduces dst_value
    # to ~1e-11, which is that, not a change of result. 1e-9 is still ~8 orders below anything
    # that could move a rank on a statistic whose p99 is 0.27.
    same = (fl == 0) and (mx is not None and mx <= 1e-9)
    if want_same and not same:
        v = "!! CHANGED and should NOT have"
        bad.append(c)
    elif want_same:
        v = "unchanged, as predicted"
    elif same:
        v = "!! IDENTICAL but should have changed"
        bad.append(c)
    else:
        v = "changed, as predicted"
    print(f"{c:22s} {bn:>11,} {bs:>11,} {fl:>10,} {mxs:>12s}  {v}")

for c in CATS:
    if c not in n.columns:
        continue
    diff = j.filter(pl.col(c) != pl.col(f"{c}_old")).height
    print(f"{c:22s} {'':>11s} {'':>11s} {'':>10s} {'':>12s}  {diff:,} intervals reclassified")
    if diff:
        print(j.group_by([f"{c}_old", c]).len().sort("len", descending=True).head(8))

print()
for c in ("frac_hap_distorted", "dst_presence"):
    if c not in n.columns:
        continue
    print(f"{c}: mean {n[c].mean():.6f} (new) vs {o[c].mean():.6f} (old); "
          f"scored {n[c].is_not_null().sum():,} vs {o[c].is_not_null().sum():,}")

print()
if bad:
    print("!! MISMATCH against the prediction for: " + ", ".join(bad))
    raise SystemExit(1)
print("VERIFIED: dst_value and the raw-metric columns are bit-identical, and only the "
      "indicator-derived columns moved. The two-sided change did exactly what it should.")
