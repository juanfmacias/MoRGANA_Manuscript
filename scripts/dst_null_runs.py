"""Hit list of significant D_ST RUNS for one metric, with the ancestry that drives each.

Why this exists instead of top_runs.<metric>.tsv from dst_null_extract.py: that table ranked by
min_q alone, and the top ~200 runs are a TIE at the q floor -- with ~4M matched null draws the
smallest attainable Phipson-Smyth p is ~2.5e-7, and after BH the floor is ~4.3e-5 -- so the
order inside the tie was arbitrary. It also had no `end`, and said nothing about WHICH ancestry
cluster carries the signal, which is the whole point of a hit (ELN: "so a hit says WHICH
ancestry is affected, not merely that ancestry matters").

A RUN is a maximal set of contiguous 1 kb reference bins with q < --q. Per run:
  contig, start, end, len_bins, n_bins_kb
  min_q, floor_q      -- floor_q = TRUE when min_q equals the global minimum (tied at the floor)
  max_dst, mean_dst   -- effect size; the tie-breaker inside the q floor
  peak_start          -- the bin carrying max_dst
  mean_<cluster> x4   -- per-ancestry mean of the raw metric AT THE PEAK BIN
  outlier_cluster     -- the cluster whose mean is farthest from the mean of the other three
  outlier_dir         -- 'high' (that ancestry leaks more) or 'low' (leaks less)
  outlier_gap         -- that distance, in metric units
  n_hap, n_clusters   -- the partition's sample structure at the peak bin

Sorted by min_q ascending, then max_dst descending. Written in full and as a top-500.

Usage: dst_null_runs.py <null.parquet> <observed.parquet> <out_prefix> [--q 0.05]
"""
import sys

import polars as pl

NULL, OBS, PREFIX = sys.argv[1], sys.argv[2], sys.argv[3]
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
BIN = 1000
KEY = ["contig", "start", "end"]

# a presence null (analysis/null/presence/) carries dst_presence instead of dst_value
DCOL = "dst_presence" if "dst_presence" in pl.read_parquet_schema(NULL) else "dst_value"
null = (pl.read_parquet(NULL, columns=KEY + ["n_hap", "n_clusters", DCOL, "q_bh"])
          .rename({DCOL: "dst_value"}))
print(f"D_ST column: {DCOL}", flush=True)
obs = pl.read_parquet(OBS)
known = {"contig", "start", "end", "n_hap", "n_clusters", "mean_leakage", "dst_value",
         "invariance", "frac_hap_distorted", "dst_presence", "invariance_presence",
         "n_distorted", "dst_magnitude"}
CL = [c for c in obs.columns if c not in known]          # the four centroid-mean columns
print(f"ancestry-cluster mean columns: {CL}", flush=True)

sig = (null.filter(pl.col("q_bh") < Q)
           .join(obs.select(KEY + CL), on=KEY, how="left")
           .sort("contig", "start"))
qfloor = float(sig["q_bh"].min())
print(f"{sig.height:,} bins at q < {Q}; q floor = {qfloor:.3e} "
      f"({sig.filter(pl.col('q_bh') == qfloor).height:,} bins tied at it)", flush=True)

sig = (sig.with_columns(((pl.col("start") - pl.col("start").shift(1).over("contig")) != BIN)
                        .fill_null(True).alias("brk"))
          .with_columns(pl.col("brk").cum_sum().alias("run")))

# per-run aggregates
runs = (sig.group_by("contig", "run")
           .agg(pl.col("start").min().alias("start"), pl.col("end").max().alias("end"),
                pl.len().alias("len_bins"), pl.col("q_bh").min().alias("min_q"),
                pl.col("dst_value").max().alias("max_dst"),
                pl.col("dst_value").mean().alias("mean_dst")))

# the peak bin of each run carries the cluster means -- that is where "which ancestry" is read
peak = (sig.sort("dst_value", descending=True)
           .group_by("contig", "run").first()
           .select("contig", "run", pl.col("start").alias("peak_start"), "n_hap", "n_clusters",
                   *CL))
runs = runs.join(peak, on=["contig", "run"], how="left")

# outlier cluster at the peak: the one farthest from the mean of the others. Nulls (a cluster
# absent or under --min-group at that bin) are skipped, not treated as zero.
exprs = []
for c in CL:
    others = [o for o in CL if o != c]
    exprs.append((pl.col(c) - pl.mean_horizontal([pl.col(o) for o in others])).alias(f"_gap_{c}"))
runs = runs.with_columns(exprs)
gapcols = [f"_gap_{c}" for c in CL]
runs = (runs.with_columns(pl.max_horizontal([pl.col(g).abs() for g in gapcols]).alias("outlier_gap"))
            .with_columns(
                pl.coalesce([pl.when(pl.col(g).abs() == pl.col("outlier_gap")).then(pl.lit(c))
                             for g, c in zip(gapcols, CL)]).alias("outlier_cluster"),
                pl.coalesce([pl.when(pl.col(g).abs() == pl.col("outlier_gap"))
                               .then(pl.when(pl.col(g) > 0).then(pl.lit("high")).otherwise(pl.lit("low")))
                             for g in gapcols]).alias("outlier_dir"))
            .with_columns((pl.col("min_q") == qfloor).alias("floor_q"),
                          (pl.col("len_bins") * BIN / 1000).alias("n_bins_kb"))
            .drop(gapcols)
            .rename({c: f"mean_{c}" for c in CL})
            .select("contig", "start", "end", "len_bins", "min_q", "floor_q", "max_dst",
                    "mean_dst", "peak_start", "outlier_cluster", "outlier_dir", "outlier_gap",
                    *[f"mean_{c}" for c in CL], "n_hap", "n_clusters")
            .sort(["min_q", "max_dst"], descending=[False, True]))

runs.write_csv(f"{PREFIX}.all_runs.tsv", separator="\t")
runs.head(500).write_csv(f"{PREFIX}.top500_runs.tsv", separator="\t")
print(f"\n{runs.height:,} runs -> {PREFIX}.all_runs.tsv  (+ top500)")
print(f"tied at the q floor: {runs.filter(pl.col('floor_q')).height:,} runs -- inside the tie "
      f"the order is by max_dst")
print("\noutlier ancestry across all runs:")
print(runs.group_by("outlier_cluster", "outlier_dir").len().sort("len", descending=True))
print("\nrun length:")
print(runs["len_bins"].describe())
print("\ntop 15:")
with pl.Config(tbl_cols=12, tbl_width_chars=160, fmt_str_lengths=18):
    print(runs.head(15).select("contig", "start", "end", "len_bins", "min_q", "max_dst",
                               "outlier_cluster", "outlier_dir", "outlier_gap", "n_hap"))
