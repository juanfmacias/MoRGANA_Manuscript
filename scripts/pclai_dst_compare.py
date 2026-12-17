"""Compare two D_ST tables that should be the same computation: exact where exactness is
possible, tolerance where floating point makes bit-identity meaningless.

The D_ST statistic is `ss_between / ss_total` with `ss = sq - s**2/n` -- catastrophic
cancellation at the median interval, where 456 haplotypes are nearly identical. polars sums a
group's rows in whatever order its threads reach them, so two runs over identical rows agree
only to ~1e-6 on such ratios. That is already on record: pclai_dst_null.py's identity check and
the Population_differentiation ELN entry set 1e-3 as the tolerance -- the level at which a
discrepancy could move an interval's rank or its side of a q-value cut on a statistic whose
p99 is ~0.27. Same criterion here. Measured 2026-09-08 (chr21 x 456, job 46737469): means
3e-16, presence 3e-14, dst_value 8e-6, dst_magnitude 2e-5.

  EXACT   contig start end n_hap n_clusters n_distorted invariance invariance_presence
          and every per-cluster mean column's NULL PATTERN
  <= TOL  mean_leakage dst_value dst_presence dst_magnitude frac_hap_distorted, cluster means

Prints per-column |delta| p50 / p99 / max so the record shows WHAT the disagreement was, and
exits 1 on any exact mismatch, null-pattern mismatch, row/column mismatch, or max > TOL.

Usage: pclai_dst_compare.py <a.parquet> <b.parquet> [--tol 1e-3]
"""
import sys

import polars as pl

A, B = sys.argv[1], sys.argv[2]
TOL = float(sys.argv[sys.argv.index("--tol") + 1]) if "--tol" in sys.argv else 1e-3
KEY = ["contig", "start", "end"]
EXACT = ["n_hap", "n_clusters", "n_distorted", "invariance", "invariance_presence"]

a, b = pl.read_parquet(A), pl.read_parquet(B)
print(f"A {a.height:,} x {a.width}   B {b.height:,} x {b.width}   tol {TOL:g}")
bad = []
if a.columns != b.columns:
    bad.append(f"columns differ: {sorted(set(a.columns) ^ set(b.columns))}")
if a.schema != b.schema:
    bad.append("schema differs")
if a.height != b.height:
    bad.append(f"row counts differ: {a.height:,} vs {b.height:,}")
if bad:
    print("\n".join("!! " + x for x in bad)); sys.exit(1)

a, b = a.sort(KEY), b.sort(KEY)
if not a.select(KEY).equals(b.select(KEY)):
    print("!! key sets differ"); sys.exit(1)

print(f"\n{'column':32s} {'exact?':>7s} {'nullpat':>7s} {'|d| p50':>10s} {'|d| p99':>10s} {'|d| max':>10s}  verdict")
print("-" * 92)
for c in [x for x in a.columns if x not in KEY]:
    xa, xb = a[c], b[c]
    nullpat = (xa.is_null() == xb.is_null()).all()
    if c in EXACT or xa.dtype in (pl.Utf8, pl.String, pl.Boolean) or xa.dtype.is_integer():
        same = xa.equals(xb)
        v = "ok" if same else "!! EXACT MISMATCH"
        if not same:
            bad.append(c)
        print(f"{c:32s} {str(same):>7s} {str(nullpat):>7s} {'':>10s} {'':>10s} {'':>10s}  {v}")
        continue
    d = (xa - xb).abs().drop_nulls()
    if not nullpat:
        bad.append(f"{c} null pattern"); v = "!! NULL PATTERN DIFFERS"
        print(f"{c:32s} {'':>7s} {str(nullpat):>7s} {'':>10s} {'':>10s} {'':>10s}  {v}")
        continue
    if not len(d):
        print(f"{c:32s} {'':>7s} {str(nullpat):>7s} {'(all null)':>10s}  ok"); continue
    p50, p99, mx = d.quantile(0.5), d.quantile(0.99), d.max()
    v = "ok (below rank-moving tolerance)" if mx <= TOL else "!! EXCEEDS TOL"
    if mx == 0:
        v = "identical"
    if mx > TOL:
        bad.append(f"{c} max|d|={mx:.3e}")
    print(f"{c:32s} {'':>7s} {str(nullpat):>7s} {p50:>10.2e} {p99:>10.2e} {mx:>10.2e}  {v}")

print()
if bad:
    print("FAILED: " + "; ".join(str(x) for x in bad)); sys.exit(1)
print(f"VALIDATED: keys, counts and classes identical; float columns agree to <= {TOL:g}.")
