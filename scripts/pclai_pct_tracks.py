"""Browser tracks from pclai_pct_by_cluster.py's table: per pCLAI cluster, the fraction of
haplotypes with that local ancestry whose motif call is distorted / strong, one bigWig-ready
bedGraph per (indicator, cluster). COHORT-LEVEL, GRCh38 coordinates, named `cohort.*` so they
never read as one assembly's output:

    cohort.pct_distorted.<label>.bedGraph     n_distorted / n_hap   in [0, 1]
    cohort.pct_strong.<label>.bedGraph        n_strong    / n_hap   in [0, 1]

<label> is the filename-safe centroid from the table (mapping in <table>.params.json). Gaps mean
the cluster had fewer than min_group haplotypes at that interval (or the interval is not
ancestry-called at all). Overwrites in place.

Usage: pclai_pct_tracks.py <pct_by_cluster.parquet> <tracks_dir> <genome.fa.fai>
"""
import os
import sys

import polars as pl

TAB, OUT, FAI = sys.argv[1], sys.argv[2].rstrip("/"), sys.argv[3]
os.makedirs(OUT, exist_ok=True)
sizes = {}
for line in open(FAI):
    f = line.split("\t")
    sizes[f[0]] = int(f[1])

t = pl.read_parquet(TAB)
t = (t.filter((pl.col("start") >= 0) & pl.col("contig").is_in(list(sizes)))
       .with_columns(pl.col("contig").replace_strict(sizes, return_dtype=pl.Int64).alias("_len"))
       .filter(pl.col("start") < pl.col("_len"))
       .with_columns(pl.min_horizontal("end", "_len").alias("end")))
print(f"{t.height:,} (interval, cluster) rows; clusters: {sorted(t['label'].unique().to_list())}")
for ind in ("pct_distorted", "pct_strong"):
    for lab in sorted(t["label"].unique().to_list()):
        s = (t.filter(pl.col("label") == lab)
               .select("contig", "start", "end", ind).sort(["contig", "start"]))
        p = f"{OUT}/cohort.{ind}.{lab}.bedGraph"
        s.write_csv(p, separator="\t", include_header=False)
        print(f"  {ind:14s} {lab:16s} {s.height:10,d} intervals  mean {s[ind].mean():.4f}  "
              f">=0.5: {(s[ind] >= 0.5).sum():,}  -> {os.path.basename(p)}")
