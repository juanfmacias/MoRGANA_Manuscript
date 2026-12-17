"""Full D_ST distribution per metric — HPRC r2, 192 haplotypes / 96 donors.

Quantiles, histogram, and exceedance counts. `dst_value` only: the raw-metric partition
is the statistic to quote, and mixing it with the presence/magnitude variants in one
distribution would blend three different questions.

Emits a tidy TSV for plotting alongside the printed summary.
"""
import glob, os, polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis"
EDGES = [0.0, 0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.75, 1.01]
QS = [0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99, 0.999]
THRESH = [0.05, 0.10, 0.20, 0.30, 0.50]

rows = []
for p in sorted(glob.glob(f"{D}/cohort.dst_*.parquet")):
    m = os.path.basename(p).replace("cohort.dst_", "").replace(".parquet", "")
    v = pl.read_parquet(p, columns=["dst_value"])["dst_value"].drop_nulls().drop_nans()
    n = len(v)
    print(f"\n=== {m}   n = {n:,} intervals scored ===")
    print("  quantiles: " + "  ".join(f"p{int(q*1000)/10:g}={v.quantile(q):.4f}" for q in QS))
    print(f"  mean {v.mean():.4f}   sd {v.std():.4f}")
    print("  histogram:")
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        c = int(((v >= lo) & (v < hi)).sum())
        bar = "#" * int(60 * c / n) if n else ""
        print(f"    [{lo:4.2f},{hi:4.2f})  {c:>10,}  {100*c/n:>6.2f}%  {bar}")
        rows.append({"metric": m, "lo": lo, "hi": hi, "n": c, "pct": 100*c/n})
    print("  exceedance:")
    for t in THRESH:
        c = int((v >= t).sum())
        print(f"    >= {t:.2f}   {c:>10,}   {100*c/n:>6.3f}%")
pl.DataFrame(rows).write_csv(
    "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/dst_histogram.tsv",
    separator="\t")
print("\nwrote analysis/dst_histogram.tsv")
