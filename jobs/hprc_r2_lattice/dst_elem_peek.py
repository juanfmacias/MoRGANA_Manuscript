"""Sanity-check the D_ST per-element tables before anything is read off them.

Checks, in order of what they cost to get wrong:
  1. is __pooled null everywhere, as predicted? D_ST has no numerator/denominator, so a
     populated __pooled would mean something is being summed that should not be.
  2. is __bpmean populated? that is the column to rank on.
  3. do the three cCRE classes separate, and in a direction that makes sense?
"""
import polars as pl

A = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis"
K = "dst_value.ref_align_source_leakage"      # the most differentiated metric

g = pl.read_parquet(f"{A}/cohort.dst.genes.parquet")
print(f"genes {g.height:,} x {g.width}")
print("stat columns for one metric:", [c for c in g.columns if c.startswith(K)])
print(f"  __pooled null: {g[K+'__pooled'].null_count():,}/{g.height:,}  (expect: all)")
print(f"  __bpmean null: {g[K+'__bpmean'].null_count():,}/{g.height:,}")
v = g[K+"__bpmean"].drop_nulls().drop_nans()
print(f"  __bpmean  n {len(v):,}  mean {v.mean():.4f}  median {v.median():.4f}  "
      f"p99 {v.quantile(0.99):.4f}  max {v.max():.4f}")

print("\ntop genes by D_ST (source leakage), n_bins_total >= 5:")
t = (g.filter(pl.col("n_bins_total") >= 5)
      .select("feature_id", "chrom", "start", "gene_type", "n_bins_total", K+"__bpmean")
      .drop_nulls().sort(K+"__bpmean", descending=True).head(15))
for r in t.iter_rows(named=True):
    print(f"  {r['feature_id']:<20} {r['chrom']:<6} {r['start']:>11,} "
          f"{str(r['gene_type'])[:20]:<20} bins {r['n_bins_total']:>4}  {r[K+'__bpmean']:.4f}")

c = pl.read_parquet(f"{A}/cohort.dst.ccre.parquet")
print(f"\ncCREs {c.height:,} x {c.width}   by class:")
s = (c.group_by("ccre_class")
      .agg(pl.len().alias("n"),
           pl.col(K+"__bpmean").drop_nulls().mean().round(4).alias("mean"),
           pl.col(K+"__bpmean").drop_nulls().median().round(4).alias("median"),
           pl.col(K+"__bpmean").drop_nulls().quantile(0.99).round(4).alias("p99"))
      .sort("median", descending=True))
print(s)

print("\ngenes vs cCREs vs genome, same metric:")
print(f"  genes  median {g[K+'__bpmean'].drop_nulls().median():.4f}")
print(f"  cCREs  median {c[K+'__bpmean'].drop_nulls().median():.4f}")
print(f"  genome median 0.0282   (all scored intervals, from the D_ST distribution)")
