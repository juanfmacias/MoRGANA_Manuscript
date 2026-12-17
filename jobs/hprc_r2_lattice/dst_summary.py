"""Summarise D_ST across the five metrics — HPRC r2, 192 haplotypes / 96 donors.

`dst_value` is the statistic to quote (pclai_dst.py: raw-metric partition, no threshold,
nothing discarded). `dst_presence` / `dst_magnitude` are the zero-inflation split.

For the two motif INDICATORS (is_distorted, is_strong) values are already 0/1, so
dst_value IS the presence partition and the magnitude variant is degenerate by
construction — noted, not quoted.

Scale (batch01 record): 0 = all variation within ancestry groups; 1 = essentially
ancestry-specific; 0.3 = ~30% attributable to ancestry group.
"""
import glob, os, polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis"
for p in sorted(glob.glob(f"{D}/cohort.dst_*.parquet")):
    m = os.path.basename(p).replace("cohort.dst_", "").replace(".parquet", "")
    df = pl.read_parquet(p)
    print(f"\n=== {m} ===")
    print(f"  rows {df.height:,}")
    print(f"  cols {df.columns}")
    for c in ("dst_value", "dst_presence", "dst_magnitude"):
        if c not in df.columns:
            continue
        v = df[c].drop_nulls().drop_nans()
        if not len(v):
            print(f"  {c:<14} (all null)"); continue
        print(f"  {c:<14} n {len(v):>10,}  mean {v.mean():.4f}  median {v.median():.4f}  "
              f"p90 {v.quantile(0.9):.4f}  p99 {v.quantile(0.99):.4f}  max {v.max():.4f}")
    if "dst_value" in df.columns and {"contig", "start"} <= set(df.columns):
        top = df.filter(pl.col("dst_value").is_not_null()).sort("dst_value", descending=True).head(5)
        print("  top intervals by dst_value:")
        for r in top.iter_rows(named=True):
            print(f"    {r['contig']}:{r['start']:,}  {r['dst_value']:.4f}")
