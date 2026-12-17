"""Tidy tables for the D_ST permutation-null figures.

Reads the null outputs and reshapes them into things that can be LOOKED at, in the same shape
as the exploration extract: histograms, quantile grids, per-stratum comparisons, a genome map,
and -- the one that matters for interpretation -- the distribution of contiguous significant
RUNS, because ~100 adjacent 1 kb bins share one pCLAI ancestry window and a run is one finding.

EMITS, under <out>/:
  ratio_vs_n.tsv        obs/null median and its ratio against n, per stratum per metric.
                        The validity figure: this must sit at or above 1 everywhere.
  ecdf_obs_null.tsv     observed and null quantile grids for representative strata
  phist.tsv             p_emp histogram, per metric  (uniform under the null, spike at 0 = signal)
  qhist.tsv             q_bh quantile grid, per metric
  qq.tsv                observed vs null quantiles, per metric, on the pooled scored set
  genome_q.tsv          1 Mb bins: scored, significant at q<0.05, fraction
  runs.tsv              contiguous q<0.05 run lengths -- bins vs INDEPENDENT findings
  headline.tsv          per metric: scored, q thresholds, runs

Usage: dst_null_extract.py <null_dir> <out_dir>
"""
import glob
import os
import sys

import polars as pl

SRC = sys.argv[1].rstrip("/")
OUT = sys.argv[2].rstrip("/")
os.makedirs(OUT, exist_ok=True)

BIN = 1000          # reference bin size, for run detection
MB = 1_000_000

paths = sorted(glob.glob(f"{SRC}/cohort.dst_null.*.parquet"))
metrics = [os.path.basename(p).replace("cohort.dst_null.", "").replace(".parquet", "")
           for p in paths]
print(f"{len(metrics)} metrics: {', '.join(metrics)}\n", flush=True)

frames, summs = {}, {}
for m, p in zip(metrics, paths):
    frames[m] = pl.read_parquet(p)
    if "dst_presence" in frames[m].columns:        # presence null: same table, other quantity
        frames[m] = frames[m].rename({"dst_presence": "dst_value"})
    s = f"{SRC}/cohort.dst_null.{m}_summary.tsv"
    if os.path.exists(s):
        summs[m] = pl.read_csv(s, separator="\t")
    print(f"  {m:32s} {frames[m].height:>10,} intervals  "
          f"{frames[m].filter(pl.col('q_bh').is_not_null()).height:>10,} with q", flush=True)

# ---------------------------------------------------------------- ratio vs n
# THE VALIDITY FIGURE. Parse the n floor out of the stratum label so it can go on a real axis.
rows = []
for m, s in summs.items():
    for r in s.iter_rows(named=True):
        st = r["stratum"]
        try:
            nlo = int(st.split("|")[0].lstrip("n").split("-")[0])
            k = int(st.split("|k")[1])
        except (ValueError, IndexError):
            continue
        nm = r.get("null_median")
        rows.append(dict(metric=m, stratum=st, n_lo=nlo, k=k,
                         n_intervals=r["n_intervals"], n_null=r["n_null"],
                         obs_median=r["obs_median"], null_median=nm,
                         ratio=(r["obs_median"] / nm) if nm else None,
                         obs_p99=r.get("obs_p99"), null_p99=r.get("null_p99"),
                         n_q05=r.get("n_q05"), n_q01=r.get("n_q01")))
pl.DataFrame(rows).sort("metric", "k", "n_lo").write_csv(f"{OUT}/ratio_vs_n.tsv", separator="\t")
print(f"\n-> {OUT}/ratio_vs_n.tsv", flush=True)

# ---------------------------------------------------------------- p and q distributions
G = [i / 500 for i in range(501)]
prow, qrow = [], []
for m, d in frames.items():
    pv = d["p_emp"].drop_nulls()
    if len(pv):
        h = (pl.DataFrame({"b": (pv * 100).floor().clip(0, 99).cast(pl.Int32)})
               .group_by("b").len().rename({"len": "count"}).sort("b"))
        full = pl.DataFrame({"b": list(range(100))}, schema={"b": pl.Int32})
        h = (full.join(h, on="b", how="left").with_columns(pl.col("count").fill_null(0))
                 .with_columns((pl.col("b") / 100).alias("left"), pl.lit(m).alias("metric"),
                               pl.lit(len(pv)).alias("n")))
        prow.append(h.drop("b"))
    qv = d["q_bh"].drop_nulls()
    if len(qv):
        qrow.append(pl.DataFrame({"metric": [m] * len(G), "p": G,
                                  "q": [qv.quantile(g) for g in G],
                                  "n": [len(qv)] * len(G)}))
if prow:
    pl.concat(prow).write_csv(f"{OUT}/phist.tsv", separator="\t")
    pl.concat(qrow).write_csv(f"{OUT}/qhist.tsv", separator="\t")
    print(f"-> {OUT}/phist.tsv  +  qhist.tsv", flush=True)

# ---------------------------------------------------------------- QQ, observed vs null
# Pooled over strata, so it is a summary not a test -- the per-stratum view is ratio_vs_n.
qq = []
for m in metrics:
    dpath = f"{SRC}/cohort.dst_null.{m}_dist.tsv"
    if not os.path.exists(dpath):
        continue
    nd = pl.read_csv(dpath, separator="\t")
    # rebuild an approximate null quantile grid from the binned distribution
    nd = nd.sort("left").with_columns((pl.col("count").cum_sum() / pl.col("count").sum())
                                      .alias("cum"))
    ov = frames[m]["dst_value"].drop_nulls()
    for g in [i / 200 for i in range(201)]:
        row = nd.filter(pl.col("cum") >= g).head(1)
        qq.append(dict(metric=m, p=g,
                       obs=ov.quantile(g),
                       null=(row["left"][0] if row.height else None)))
if qq:
    pl.DataFrame(qq).write_csv(f"{OUT}/qq.tsv", separator="\t")
    print(f"-> {OUT}/qq.tsv", flush=True)

# ---------------------------------------------------------------- genome map of significance
gm = []
for m, d in frames.items():
    g = (d.with_columns((pl.col("start") // MB * MB).alias("mb"))
          .group_by("contig", "mb")
          .agg(pl.len().alias("n_bins"),
               pl.col("q_bh").is_not_null().sum().alias("n_scored"),
               (pl.col("q_bh") < 0.05).sum().alias("n_sig05"),
               (pl.col("q_bh") < 0.01).sum().alias("n_sig01"),
               pl.col("dst_value").max().alias("max_dst"))
          .with_columns(pl.when(pl.col("n_scored") > 0)
                          .then(pl.col("n_sig05") / pl.col("n_scored"))
                          .otherwise(None).alias("frac_sig05"),
                        pl.lit(m).alias("metric")))
    gm.append(g)
pl.concat(gm).sort("metric", "contig", "mb").write_csv(f"{OUT}/genome_q.tsv", separator="\t")
print(f"-> {OUT}/genome_q.tsv", flush=True)

# ---------------------------------------------------------------- significant RUNS
# ~100 adjacent 1 kb bins inherit one pCLAI ancestry label, so a run of significant bins is ONE
# finding. Counting bins overstates the evidence by roughly the run length; this is the number
# that should be quoted alongside it.
rl, head = [], []
for m, d in frames.items():
    sig = (d.filter(pl.col("q_bh") < 0.05).sort("contig", "start")
             .with_columns(((pl.col("start") - pl.col("start").shift(1).over("contig")) != BIN)
                           .fill_null(True).alias("brk"))
             .with_columns(pl.col("brk").cum_sum().alias("run")))
    if not sig.height:
        continue
    runs = (sig.group_by("contig", "run")
               .agg(pl.len().alias("len_bins"), pl.col("start").min().alias("start"),
                    pl.col("q_bh").min().alias("min_q"), pl.col("dst_value").max().alias("max_dst")))
    h = (runs.group_by("len_bins").len().rename({"len": "count"}).sort("len_bins")
             .with_columns(pl.lit(m).alias("metric")))
    rl.append(h)
    scored = d.filter(pl.col("q_bh").is_not_null()).height
    head.append(dict(metric=m, scored=scored,
                     n_q20=d.filter(pl.col("q_bh") < 0.20).height,
                     n_q10=d.filter(pl.col("q_bh") < 0.10).height,
                     n_q05=sig.height, n_q01=d.filter(pl.col("q_bh") < 0.01).height,
                     pct_q05=100 * sig.height / scored,
                     n_runs=runs.height,
                     median_run=runs["len_bins"].median(),
                     max_run=runs["len_bins"].max(),
                     bins_per_run=sig.height / runs.height))
    # no per-metric top_runs.<m>.tsv here: dst_null_runs.py writes the canonical hit list
    # (hits.<m>.all_runs.tsv / top500) with `end` and the driving ancestry. Two rankings of
    # the same runs under two names is the kind of duplicate Juan does not want (2026-09-06).
if rl:
    pl.concat(rl).write_csv(f"{OUT}/runs.tsv", separator="\t")
    hd = pl.DataFrame(head).sort("pct_q05", descending=True)
    hd.write_csv(f"{OUT}/headline.tsv", separator="\t")
    print(f"-> {OUT}/runs.tsv  +  headline.tsv\n")
    print(hd)
    print("\nbins_per_run is how much counting BINS overstates the number of independent")
    print("findings. Quote runs, not bins.")
