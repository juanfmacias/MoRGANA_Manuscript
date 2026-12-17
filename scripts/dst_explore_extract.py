"""EXPLORATION extract for D_ST: emit small tidy tables that a plotter can render.

NO DECISIONS ARE MADE HERE. No threshold is applied, no null is built, nothing is called a
hit. Juan, 2026-09-05: *"the permutation null is a decision, to make an informed decision we
first need to sanity check/explore the results."* So this stage only reshapes what is already
in cohort.dst_<metric>.parquet into things that can be LOOKED at.

Everything written is small enough to re-cut by hand. The heavy per-interval tables stay
where they are; what comes out is histograms, quantile grids, 2-D count grids, composition
counts, per-chromosome summaries, and one seeded subsample per metric.

WHAT IT WRITES, under <out>/:
  schema.txt                        columns and dtypes of every input, printed not guessed
  guards.tsv                        why intervals are null: the guard cascade, per metric
  invariance.tsv                    variable / invariant_clean / invariant_distorted counts
  hist.<q>.tsv                      500-bin histogram of each D_ST quantity, per metric
  ecdf.<q>.tsv                      2001-point quantile grid (for ECDF / violin / QQ)
  structure.tsv                     n_hap, n_clusters, n_distorted distributions
  grid2d.<x>_vs_<y>.tsv             2-D count grids for the confounder checks
  cluster_means.tsv                 per-ancestry-cluster mean of the raw metric, binned
  genome.<metric>.tsv               1 Mb genome map: mean/max/count of dst + invariance mix
  perchrom.tsv                      per-chromosome summary, autosomes and sex kept separate
  metric_agreement.tsv              dst_value of each metric pair on the same interval
  subsample.<metric>.tsv            seeded 150k-interval subsample, full width

Usage: dst_explore_extract.py <analysis_dir> <out_dir> [--sub 150000] [--seed 12345]
"""
import glob
import os
import sys

import polars as pl

ANA = sys.argv[1].rstrip("/")
OUT = sys.argv[2].rstrip("/")
SUB = int(sys.argv[sys.argv.index("--sub") + 1]) if "--sub" in sys.argv else 150_000
SEED = int(sys.argv[sys.argv.index("--seed") + 1]) if "--seed" in sys.argv else 12345
os.makedirs(OUT, exist_ok=True)

PATHS = sorted(glob.glob(f"{ANA}/cohort.dst_*.parquet"))
PATHS = [p for p in PATHS if ".ccre." not in p and ".genes." not in p]
if not PATHS:
    raise SystemExit(f"no cohort.dst_*.parquet in {ANA}")

METRICS = [os.path.basename(p).replace("cohort.dst_", "").replace(".parquet", "")
           for p in PATHS]
print(f"{len(METRICS)} metric tables: {', '.join(METRICS)}\n", flush=True)

QUANTS = ["dst_value", "dst_presence", "dst_magnitude"]
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SEXCHROM = ["chrX", "chrY"]

# ---------------------------------------------------------------- load + schema
frames = {}
with open(f"{OUT}/schema.txt", "w") as fh:
    for m, p in zip(METRICS, PATHS):
        d = pl.read_parquet(p)
        frames[m] = d
        fh.write(f"=== {m}  ({d.height:,} intervals, {os.path.getsize(p)/1e6:.1f} MB)\n")
        for k, v in d.schema.items():
            fh.write(f"    {k:26s} {v}\n")
        fh.write("\n")
        print(f"  {m:32s} {d.height:>10,} intervals  {len(d.columns)} cols", flush=True)
print(f"\n-> {OUT}/schema.txt", flush=True)

# every table should cover the same reference intervals; say so rather than assume it
heights = {m: d.height for m, d in frames.items()}
if len(set(heights.values())) != 1:
    print(f"\n!! interval counts DIFFER between metrics: {heights}", flush=True)

# ---------------------------------------------------------------- guard cascade
# Why is an interval unscored? The guards in pclai_dst.py null an interval for four distinct
# reasons and they are not interchangeable. Count each one instead of reporting "N scored".
rows = []
for m, d in frames.items():
    n = d.height
    for q in QUANTS:
        if q not in d.columns:
            continue
        scored = d.filter(pl.col(q).is_not_null()).height
        rows.append(dict(metric=m, quantity=q, stage="total_intervals", n=n))
        rows.append(dict(metric=m, quantity=q, stage="scored", n=scored))
        rows.append(dict(metric=m, quantity=q, stage="null", n=n - scored))
    if "n_hap" in d.columns:
        rows.append(dict(metric=m, quantity="dst_value", stage="fail_min_hap",
                         n=d.filter(pl.col("n_hap") < 20).height))
    if "n_clusters" in d.columns:
        rows.append(dict(metric=m, quantity="dst_value", stage="fail_min_clusters",
                         n=d.filter(pl.col("n_clusters") < 2).height))
    if "invariance" in d.columns:
        rows.append(dict(metric=m, quantity="dst_value", stage="zero_variance",
                         n=d.filter(pl.col("invariance") != "variable").height))
pl.DataFrame(rows).write_csv(f"{OUT}/guards.tsv", separator="\t")
print(f"-> {OUT}/guards.tsv", flush=True)

# ---------------------------------------------------------------- invariance
rows = []
for m, d in frames.items():
    for col in ("invariance", "invariance_presence"):
        if col not in d.columns:
            continue
        g = d.group_by(col).len().sort("len", descending=True)
        for cls, k in g.iter_rows():
            sub = d.filter(pl.col(col) == cls)
            mean_col = "mean_leakage" if "mean_leakage" in d.columns else None
            rows.append(dict(
                metric=m, track=col, invariance=cls, n=k,
                frac=k / d.height,
                mean_metric=(sub[mean_col].mean() if mean_col else None)))
pl.DataFrame(rows).write_csv(f"{OUT}/invariance.tsv", separator="\t")
print(f"-> {OUT}/invariance.tsv", flush=True)


# ---------------------------------------------------------------- distributions
def hist(series, lo, hi, nbins):
    """Fixed-edge histogram; returns (left_edge, count). Fixed edges so metrics overlay."""
    w = (hi - lo) / nbins
    idx = (((series - lo) / w).floor().clip(0, nbins - 1)).cast(pl.Int32)
    c = (pl.DataFrame({"b": idx}).group_by("b").len()
           .rename({"len": "count"}).sort("b"))
    full = pl.DataFrame({"b": list(range(nbins))}, schema={"b": pl.Int32})
    c = full.join(c, on="b", how="left").with_columns(pl.col("count").fill_null(0))
    return c.with_columns((lo + pl.col("b") * w).alias("left"),
                          (lo + (pl.col("b") + 1) * w).alias("right")).drop("b")


for q in QUANTS:
    hrows, erows = [], []
    for m, d in frames.items():
        if q not in d.columns:
            continue
        s = d[q].drop_nulls()
        if not len(s):
            continue
        h = hist(s, 0.0, 1.0, 500).with_columns(pl.lit(m).alias("metric"),
                                                pl.lit(len(s)).alias("n_scored"))
        hrows.append(h)
        grid = [i / 2000 for i in range(2001)]
        erows.append(pl.DataFrame({
            "metric": [m] * len(grid), "p": grid,
            "value": [s.quantile(g) for g in grid], "n_scored": [len(s)] * len(grid)}))
    if hrows:
        pl.concat(hrows).write_csv(f"{OUT}/hist.{q}.tsv", separator="\t")
        pl.concat(erows).write_csv(f"{OUT}/ecdf.{q}.tsv", separator="\t")
        print(f"-> {OUT}/hist.{q}.tsv  +  ecdf.{q}.tsv", flush=True)

# ---------------------------------------------------------------- structure
rows = []
for m, d in frames.items():
    for col in ("n_hap", "n_clusters", "n_distorted"):
        if col not in d.columns:
            continue
        g = d.group_by(col).len().sort(col)
        for v, k in g.iter_rows():
            rows.append(dict(metric=m, field=col, value=v, n=k))
pl.DataFrame(rows).write_csv(f"{OUT}/structure.tsv", separator="\t")
print(f"-> {OUT}/structure.tsv", flush=True)


# ---------------------------------------------------------------- 2-D grids
def grid2d(d, xcol, ycol, xlo, xhi, ylo, yhi, nx=120, ny=120):
    sub = d.select(xcol, ycol).drop_nulls()
    if not sub.height:
        return None
    wx, wy = (xhi - xlo) / nx, (yhi - ylo) / ny
    g = (sub.with_columns(
            (((pl.col(xcol) - xlo) / wx).floor().clip(0, nx - 1)).cast(pl.Int32).alias("ix"),
            (((pl.col(ycol) - ylo) / wy).floor().clip(0, ny - 1)).cast(pl.Int32).alias("iy"))
           .group_by("ix", "iy").len().rename({"len": "count"}))
    return g.with_columns((xlo + (pl.col("ix") + 0.5) * wx).alias("x"),
                          (ylo + (pl.col("iy") + 0.5) * wy).alias("y")).drop("ix", "iy")


# The confounder checks. Each asks a specific question:
#   dst_value vs n_hap        -> is differentiation just small-sample noise?
#   dst_value vs mean_metric  -> is it only scored where distortion is high anyway?
#   dst_value vs frac_distorted -> how do the raw and indicator versions relate?
#   dst_value vs dst_presence -> do the three quantities agree, or are they different findings?
# mean_leakage and frac_hap_distorted get a DATA-DRIVEN x range, not [0,1]:
# ref_align_coverage_imbalance is SIGNED and unbounded (mean -0.009 overall, +2.11 among
# invariant_distorted), so a fixed [0,1] silently clips it into the end bins. The bounded
# metrics are unaffected. dst_* are ratios of sums of squares and genuinely live in [0,1].
PAIRS = [("n_hap", "dst_value", None, None, 0.0, 1.0),
         ("mean_leakage", "dst_value", None, None, 0.0, 1.0),
         ("frac_hap_distorted", "dst_value", None, None, 0.0, 1.0),
         ("dst_presence", "dst_value", 0.0, 1.0, 0.0, 1.0),
         ("dst_magnitude", "dst_value", 0.0, 1.0, 0.0, 1.0)]
for xcol, ycol, xlo, xhi, ylo, yhi in PAIRS:
    parts = []
    for m, d in frames.items():
        if xcol not in d.columns or ycol not in d.columns:
            continue
        # robust range: 0.1-99.9 pct, so one extreme interval does not compress the grid
        col = d[xcol].drop_nulls()
        if not len(col):
            continue
        lo = xlo if xlo is not None else float(col.quantile(0.001))
        hi = xhi if xhi is not None else float(col.quantile(0.999))
        if hi <= lo:
            lo, hi = float(col.min()), float(col.max())
        if hi <= lo:
            continue
        g = grid2d(d, xcol, ycol, lo, hi, ylo, yhi)
        if g is not None:
            parts.append(g.with_columns(pl.lit(m).alias("metric"),
                                        pl.lit(lo).alias("x_lo"), pl.lit(hi).alias("x_hi"),
                                        pl.lit(float(col.min())).alias("x_min"),
                                        pl.lit(float(col.max())).alias("x_max")))
    if parts:
        f = f"{OUT}/grid2d.{xcol}_vs_{ycol}.tsv"
        pl.concat(parts).write_csv(f, separator="\t")
        print(f"-> {f}", flush=True)

# ---------------------------------------------------------------- cluster means
# The four ancestry-cluster columns. Their marginal distributions say whether one cluster is
# systematically more distorted -- which would drive D_ST everywhere, not locally.
rows = []
for m, d in frames.items():
    known = {"contig", "start", "end", "n_hap", "n_clusters", "mean_leakage", "dst_value",
             "invariance", "frac_hap_distorted", "dst_presence", "invariance_presence",
             "n_distorted", "dst_magnitude"}
    ccols = [c for c in d.columns if c not in known]
    for c in ccols:
        s = d[c].drop_nulls()
        if not len(s):
            continue
        h = hist(s, 0.0, 1.0, 200)
        for left, right, cnt in h.select("left", "right", "count").iter_rows():
            rows.append(dict(metric=m, cluster=str(c), left=left, right=right, count=cnt))
if rows:
    pl.DataFrame(rows).write_csv(f"{OUT}/cluster_means.tsv", separator="\t")
    print(f"-> {OUT}/cluster_means.tsv", flush=True)

# ---------------------------------------------------------------- genome map
MB = 1_000_000
for m, d in frames.items():
    if "dst_value" not in d.columns:
        continue
    g = (d.with_columns((pl.col("start") // MB * MB).alias("mb"))
          .group_by("contig", "mb")
          .agg(pl.len().alias("n_bins"),
               pl.col("dst_value").drop_nulls().len().alias("n_scored"),
               pl.col("dst_value").mean().alias("mean_dst"),
               pl.col("dst_value").max().alias("max_dst"),
               pl.col("dst_value").quantile(0.9).alias("p90_dst"),
               (pl.col("invariance") == "invariant_clean").sum().alias("n_inv_clean"),
               (pl.col("invariance") == "invariant_distorted").sum().alias("n_inv_dist"),
               pl.col("mean_leakage").mean().alias("mean_metric"))
          .sort("contig", "mb"))
    g.write_csv(f"{OUT}/genome.{m}.tsv", separator="\t")
    print(f"-> {OUT}/genome.{m}.tsv  ({g.height:,} Mb bins)", flush=True)

# ---------------------------------------------------------------- per chromosome
rows = []
for m, d in frames.items():
    if "dst_value" not in d.columns:
        continue
    g = (d.group_by("contig")
          .agg(pl.len().alias("n_bins"),
               pl.col("dst_value").drop_nulls().len().alias("n_scored"),
               pl.col("dst_value").median().alias("median_dst"),
               pl.col("dst_value").mean().alias("mean_dst"),
               pl.col("dst_value").quantile(0.99).alias("p99_dst"),
               pl.col("mean_leakage").mean().alias("mean_metric"),
               (pl.col("invariance") == "invariant_clean").sum().alias("n_inv_clean"),
               (pl.col("invariance") == "invariant_distorted").sum().alias("n_inv_dist"))
          .with_columns(pl.lit(m).alias("metric")))
    rows.append(g)
per = pl.concat(rows).with_columns(
    pl.when(pl.col("contig").is_in(AUTOSOMES)).then(pl.lit("autosome"))
      .when(pl.col("contig").is_in(SEXCHROM)).then(pl.lit("sex"))
      .otherwise(pl.lit("other")).alias("chrom_class"))
per.sort("metric", "contig").write_csv(f"{OUT}/perchrom.tsv", separator="\t")
print(f"-> {OUT}/perchrom.tsv", flush=True)

# ---------------------------------------------------------------- metric agreement
base = None
for m, d in frames.items():
    if "dst_value" not in d.columns:
        continue
    s = d.select("contig", "start", "end", pl.col("dst_value").alias(m))
    base = s if base is None else base.join(s, on=["contig", "start", "end"], how="full",
                                            coalesce=True)
if base is not None:
    cols = [c for c in base.columns if c not in ("contig", "start", "end")]
    parts = []
    for i, a in enumerate(cols):
        for b in cols[i + 1:]:
            g = grid2d(base, a, b, 0.0, 1.0, 0.0, 1.0, nx=100, ny=100)
            if g is not None:
                both = base.select(a, b).drop_nulls().height
                parts.append(g.with_columns(pl.lit(a).alias("metric_x"),
                                            pl.lit(b).alias("metric_y"),
                                            pl.lit(both).alias("n_both")))
    if parts:
        pl.concat(parts).write_csv(f"{OUT}/metric_agreement.tsv", separator="\t")
        print(f"-> {OUT}/metric_agreement.tsv", flush=True)

# ---------------------------------------------------------------- subsample
for m, d in frames.items():
    n = min(SUB, d.height)
    d.sample(n=n, seed=SEED).sort("contig", "start") \
     .write_csv(f"{OUT}/subsample.{m}.tsv", separator="\t")
    print(f"-> {OUT}/subsample.{m}.tsv  ({n:,} of {d.height:,})", flush=True)

print("\nEXTRACT COMPLETE. Nothing above applied a threshold or built a null.", flush=True)
