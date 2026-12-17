"""How do the distortion metrics behave as the bin grid is refined? Tidy trends across the sweep arms.

Juan, 2026-09-17: "let's look at the trends in the data first" — before spending a 700 GB reservation on the 75 bp
arm, read what the 1000 / 500 / 250 arms already say.

The arms share their BAMs by symlink (MoRGANA), so every difference here is binning and nothing else. That makes
each quantity fall into one of three groups, and sorting them is the point of this script:

  INVARIANT BY CONSTRUCTION  — pooled ratios. sum(numerator)/sum(denominator) is a mass-weighted quantity whose
     inputs are base pairs, so refining the grid re-partitions the same base pairs and the pooled value should
     barely move. If it does move, that is the measurement changing, not the grid.
  SCALES WITH THE GRID       — counts of bins. Nothing to learn beyond "the arms are on the grid they claim".
  GENUINELY BIN-DEPENDENT    — the per-bin DISTRIBUTION. A finer grid resolves a distorted stretch from its quiet
     neighbours, so the distribution should sharpen: more mass at 0, a longer upper tail, a lower median among
     non-zero bins. This is the trend worth reading, and it is the one that says whether 1 kb is averaging away
     structure the manuscript would want.

EMITS, into <packet>/analysis/ :
  bin_sweep.pooled.tsv        arm x coordinate_system x metric: pooled ratio, numerator, denominator, n_bins,
                              n_ok/n_no_synteny/n_no_synteny_source
  bin_sweep.quantiles.tsv     arm x coordinate_system x metric x quantile: the per-bin distribution, over ok rows,
                              both including and excluding exact zeros
  bin_sweep.mass.tsv          arm x coordinate_system x metric: where the METRIC MASS sits -- the share of total
                              numerator carried by the top 1 %, 5 %, 10 % of bins. Concentration is the thing a
                              coarse grid dilutes, so this is the sharpest single trend.
  bin_sweep.motifs.tsv        arm x coordinate_system x motif: n_bins and bp, so labels are comparable in bp

Usage: bin_sweep_trends.py <packet_dir> <arm:bin> [<arm:bin> ...]
"""
import os
import resource
import sys

import polars as pl

atexit_msg = True
D = sys.argv[1].rstrip("/")
ARMS = [(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[2:]]
if not ARMS:
    sys.exit(__doc__)
OUT = f"{D}/analysis"
os.makedirs(OUT, exist_ok=True)
QS = [0.5, 0.75, 0.9, 0.95, 0.99, 0.999]

# The LONG metrics table is `<asm>.annotations.parquet` -- metric_name / metric_value / numerator / denominator /
# status, 12 metrics over both coordinate systems. `<asm>.motifs.parquet` is the WIDE per-node table and carries the
# motif call and its inputs as columns. Each is read for what it actually holds.
pooled, quant, mass, motifs = [], [], [], []
for arm, binsz in ARMS:
    ann = f"{D}/{arm}/HG002_mat.annotations.parquet"

    # --- motif composition, in bins AND bp so the arms are comparable at all
    mo = (pl.read_parquet(f"{D}/{arm}/HG002_mat.motifs.parquet",
                          columns=["coordinate_system", "motif", "motif_family"])
            .filter(pl.col("motif").is_not_null())
            .group_by("coordinate_system", "motif_family", "motif").agg(pl.len().alias("n_bins"))
            .with_columns(pl.lit(arm).alias("arm"), pl.lit(binsz).alias("bin"),
                          (pl.col("n_bins") * binsz).alias("bp")))
    motifs.append(mo)

    # --- pooled + status, ONE pass over the arm
    agg = (pl.scan_parquet(ann)
             .group_by("coordinate_system", "metric_name")
             .agg(pl.len().alias("n_bins"),
                  (pl.col("status") == "ok").sum().alias("n_ok"),
                  (pl.col("status") == "no_synteny").sum().alias("n_no_synteny"),
                  (pl.col("status") == "no_synteny_source").sum().alias("n_no_synteny_source"),
                  pl.col("numerator").filter(pl.col("status") == "ok").sum().alias("numerator"),
                  pl.col("denominator").filter(pl.col("status") == "ok").sum().alias("denominator"))
             .collect())
    print(f"{arm}: {agg.height} metric x coordinate-system combinations", flush=True)
    for r in agg.iter_rows(named=True):
        pooled.append(dict(arm=arm, bin=binsz, coordinate_system=r["coordinate_system"], metric=r["metric_name"],
                           pooled=(r["numerator"] / r["denominator"]) if r["denominator"] else None,
                           numerator=r["numerator"], denominator=r["denominator"], n_bins=r["n_bins"],
                           n_ok=r["n_ok"], n_no_synteny=r["n_no_synteny"],
                           n_no_synteny_source=r["n_no_synteny_source"]))

    # --- distribution + concentration, one metric at a time so memory is bounded by a column, not a table
    for r in agg.iter_rows(named=True):
        cs, metric = r["coordinate_system"], r["metric_name"]
        ok = (pl.scan_parquet(ann)
                .filter((pl.col("coordinate_system") == cs) & (pl.col("metric_name") == metric)
                        & (pl.col("status") == "ok"))
                .select("metric_value", "numerator").collect())
        v = ok["metric_value"].drop_nulls()
        nz = v.filter(v > 0)
        row = dict(arm=arm, bin=binsz, coordinate_system=cs, metric=metric,
                   n=v.len(), n_zero=v.len() - nz.len(),
                   frac_zero=(v.len() - nz.len()) / v.len() if v.len() else None, mean=v.mean())
        for q in QS:
            row[f"q{q}"] = v.quantile(q)
            row[f"nz_q{q}"] = nz.quantile(q) if nz.len() else None
        quant.append(row)

        # concentration of the NUMERATOR (the distorted base pairs), not of the ratio
        n = ok["numerator"].drop_nulls().sort(descending=True)
        tot = n.sum()
        if tot and n.len():
            cum = n.cum_sum()
            mass.append(dict(arm=arm, bin=binsz, coordinate_system=cs, metric=metric, total_numerator=tot,
                             n_bins=n.len(),
                             top1pct=float(cum[max(int(n.len() * 0.01) - 1, 0)] / tot),
                             top5pct=float(cum[max(int(n.len() * 0.05) - 1, 0)] / tot),
                             top10pct=float(cum[max(int(n.len() * 0.10) - 1, 0)] / tot),
                             # how many BP carry half the distorted mass -- bp not bins, so the arms compare
                             bp_for_half=float((cum > tot / 2).arg_max() + 1) * binsz))
        del ok, v, nz

pl.DataFrame(pooled).sort(["coordinate_system", "metric", "bin"], descending=[False, False, True]) \
  .write_csv(f"{OUT}/bin_sweep.pooled.tsv", separator="\t")
pl.DataFrame(quant).sort(["coordinate_system", "metric", "bin"], descending=[False, False, True]) \
  .write_csv(f"{OUT}/bin_sweep.quantiles.tsv", separator="\t")
pl.DataFrame(mass).sort(["coordinate_system", "metric", "bin"], descending=[False, False, True]) \
  .write_csv(f"{OUT}/bin_sweep.mass.tsv", separator="\t")
pl.concat(motifs).select("arm", "bin", "coordinate_system", "motif_family", "motif", "n_bins", "bp") \
  .sort(["coordinate_system", "motif", "bin"], descending=[False, False, True]) \
  .write_csv(f"{OUT}/bin_sweep.motifs.tsv", separator="\t")

with pl.Config(tbl_rows=60, tbl_width_chars=240, float_precision=5):
    print("\n=== POOLED (should be near-invariant: same base pairs, different partition) ===")
    print(pl.read_csv(f"{OUT}/bin_sweep.pooled.tsv", separator="\t")
            .filter(pl.col("coordinate_system") == "reference")
            .select("metric", "bin", "pooled", "numerator", "denominator", "n_ok", "n_no_synteny_source"))
    print("\n=== CONCENTRATION of distorted mass (reference track) ===")
    print(pl.read_csv(f"{OUT}/bin_sweep.mass.tsv", separator="\t")
            .filter(pl.col("coordinate_system") == "reference")
            .select("metric", "bin", "total_numerator", "top1pct", "top5pct", "top10pct", "bp_for_half"))
    print("\n=== PER-BIN DISTRIBUTION, non-zero bins (reference track) ===")
    print(pl.read_csv(f"{OUT}/bin_sweep.quantiles.tsv", separator="\t")
            .filter(pl.col("coordinate_system") == "reference")
            .select("metric", "bin", "n", "frac_zero", "nz_q0.5", "nz_q0.9", "nz_q0.99", "nz_q0.999"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB")
print(f"-> {OUT}/bin_sweep.{{pooled,quantiles,mass,motifs}}.tsv")
