"""Stage B: D_ST -- population differentiation of distortion, per reference interval.

    D_ST,j = SS_between / SS_total   across haplotypes at interval j, grouped by LOCAL ancestry

A variance-partition coefficient (eta-squared), NOT classical PST/QST. Juan's framing, from the
spec he supplied 2026-08-14: PST/QST carry quantitative-genetic assumptions -- additive genetic
variance, the conventional factor of 2 -- that do not apply here, because the "trait" is a
deterministic property of the haplotype/reference/read-transport system rather than a diploid
phenotype. So: variance partitioning, deliberately not called PST.

  0   = all variation in distortion at this interval is WITHIN ancestry groups
  1   = distortion is essentially ancestry-specific
  0.3 = ~30% of the variation is attributable to ancestry group

THE UNIT IS THE HAPLOTYPE AND DONOR IS NOT MODELLED (Juan: "bypass donor altogether ... hap1
and hap2 within a donor are modeled independently by me"). One-way partition, no nesting. This
is the right shape for LOCAL ancestry anyway: a donor's two haplotypes can sit in different
clusters at the same locus, so donor is not a level above ancestry, and nesting would push
within-donor ancestry differences into a donor term and deflate D_ST.

THREE QUANTITIES. `dst_value` is the PRIMARY one and answers the question directly; the other
two exist because the distributions are strongly zero-inflated and the split is informative.

  dst_value      on the RAW METRIC across all haplotypes with an ancestry call. No threshold,
                 no dichotomisation, nothing discarded -- "how ancestry-differentiated is
                 distortion here". This is the statistic to quote. It has variance wherever the
                 values differ at all, including entirely below the distortion threshold, so it
                 scores vastly more intervals than the indicator version does.
  dst_presence   on the INDICATOR (|value| >= --hi). "Is being distorted AT ALL
                 ancestry-specific?"
  dst_magnitude  on |value| among distorted haplotypes only. "GIVEN distortion, is its
                 SEVERITY ancestry-specific?" Null below --min-distorted.

THE INDICATOR IS TWO-SIDED (Juan, 2026-09-05: "make it two-sided"). Distortion means distance
from expectation in either direction. For a metric bounded on [0,1] -- leakage, contamination,
the 0/1 motif indicators -- `|y| >= HI` is identically `y >= HI`, so nothing changes. For
ref_align_coverage_imbalance, which is log2((Observed+pc)/(Expected+pc)) and symmetric about 0,
the old one-sided form flagged absorption and could not see depletion at all: over 518,898,649
observations it caught 4,172,806 at `y >= 0.5` while missing 6,228,778 at `y <= -0.5` of equal
magnitude (job 46604921). `invariance` and the `dst_magnitude` subset use |y| for the same
reason. `dst_value` never used the indicator and is unchanged.

A locus can score high on one and low on another, and they are different findings: one ancestry
being disproportionately distorted at all is not the same object as everyone being distorted and
one ancestry being worse.

ZERO VARIANCE IS NOT ONE STATE, AND IT IS NOT ZERO DIFFERENTIATION. Where every haplotype gives
the same answer there is nothing to partition and D_ST is UNDEFINED -- emitted as null, never as
0. But "undefined" covers two opposite situations that must not be pooled, so `invariance` names
which one:

  variable              the values differ; D_ST is defined
  invariant_clean       every haplotype is undistorted here -- the reference works for everyone
  invariant_distorted   every haplotype is distorted here -- the reference fails for everyone,
                        which is a strong finding in its own right and the exact opposite of
                        "no ancestry signal"
  (the same classification is applied to the presence indicator, in `invariance_presence`.)

SEX CHROMOSOMES ARE DROPPED (Juan, 2026-09-05). pclai_prepare.py already removes them, so this
is a defensive second filter: a prep file made before 2026-09-05, or a future pCLAI release that
does call chrX/chrY, must not silently change the denominator of a statistic that has been
reported as autosome-only. Stated, counted, and never a surprise.

DEFINITIONAL BINS ARE DROPPED. A reference bin with no syntenic donor source scores
contamination 1.0 by construction; left in, dst_presence would partly map unalignable regions
rather than ancestry-specific distortion. Flagged upstream in pclai_prepare.py.

GUARDS, all of which null the interval rather than emitting a fragile number:
  - at least --min-hap haplotypes with a value AND an ancestry call
  - at least 2 ancestry groups present
  - each contributing group has at least --min-group haplotypes
  - zero total variance (every haplotype identical) -> D_ST is undefined, emitted as null, NOT 0

PER-CONTIG since 2026-09-08. The computation is done one contig at a time and concatenated;
identical rows to the old single pass (every group key contains contig), bounded memory. The
single pass materialised 1.22e9 rows at 456 haplotypes and polars segfaulted on one metric and
silently corrupted another. `--no-chunk` keeps the old path for validation only.

Usage: pclai_dst.py <prep_dir> <out.parquet> [--metric NAME] [--hi 0.5]
                    [--min-hap 20] [--min-group 3] [--min-distorted 6] [--chrom chr1 ...]
                    [--no-chunk]
"""
import glob
import os
import sys

import polars as pl

PREP = sys.argv[1].rstrip("/")
OUT = sys.argv[2]


def _arg(flag, default, cast=float):
    return cast(sys.argv[sys.argv.index(flag) + 1]) if flag in sys.argv else default


METRIC = sys.argv[sys.argv.index("--metric") + 1] if "--metric" in sys.argv \
    else "ref_align_source_leakage"
HI = _arg("--hi", 0.5)
MIN_HAP = _arg("--min-hap", 20, int)
MIN_GROUP = _arg("--min-group", 3, int)
MIN_DIST = _arg("--min-distorted", 6, int)
CHROMS = [sys.argv[i + 1] for i, a in enumerate(sys.argv) if a == "--chrom"] or None
SEX_CHROM = ["chrX", "chrY"]        # dropped by decision, see the docstring

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
if not files:
    raise SystemExit(f"no *.pclai_metrics.parquet in {PREP}")
print(f"{len(files)} haplotypes; metric = {METRIC}; hi = {HI}", flush=True)

CHUNK = "--no-chunk" not in sys.argv     # --no-chunk = the old single pass, for validation only

lf = pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")

n_sex = (lf.filter(pl.col("contig").is_in(SEX_CHROM)).select(pl.len()).collect().item())
print(f"sex chromosomes: {n_sex:,} (haplotype, bin) rows present, dropped by decision "
      f"-- D_ST here is AUTOSOME-ONLY", flush=True)
lf = lf.filter(~pl.col("contig").is_in(SEX_CHROM) | pl.col("contig").is_null())

lf = lf.filter(pl.col("cluster").is_not_null() & pl.col(METRIC).is_not_null()
               & ~pl.col("is_definitional"))
if CHROMS:
    lf = lf.filter(pl.col("contig").is_in(CHROMS))

sel = lf.select("contig", "start", "end", "cluster", "assembly", pl.col(METRIC).alias("y"))


# TWO-SIDED indicator (Juan, 2026-09-05: "make it two-sided").
#
# `y >= HI` is right for a metric bounded on [0,1] -- leakage, contamination and the 0/1 motif
# indicators are all non-negative, so `abs(y) >= HI` is IDENTICALLY the same test on them
# (verified, job 46605417: min over all four is 0.0). It is WRONG for
# ref_align_coverage_imbalance, which is log2((Observed+pc)/(Expected+pc)) and symmetric about
# 0: `y >= HI` flags absorption and is structurally blind to depletion however severe. Measured
# over 518,898,649 observations (job 46604921), `y >= 0.5` caught 4,172,806 while `y <= -0.5`
# missed 6,228,778 of equal magnitude -- 60% of the flagged mass invisible, a factor of 1.49.
#
# So: magnitude away from expectation, not signed excess. A no-op on four metrics, the fix on
# the fifth. `dst_value` never used the indicator and is unchanged either way.
def _indicators(d: pl.DataFrame) -> pl.DataFrame:
    return d.with_columns((pl.col("y").abs() >= HI).cast(pl.Float64).alias("p"),
                          pl.col("y").abs().alias("absy"))


def partition(df, val, min_group):
    """SS_between / SS_total over `val`, grouped by cluster within each bin."""
    per_grp = (df.group_by(["contig", "start", "end", "cluster"])
                 .agg(pl.len().alias("n_g"), pl.col(val).mean().alias("m_g"),
                      (pl.col(val) ** 2).sum().alias("sq_g"), pl.col(val).sum().alias("s_g"))
                 .filter(pl.col("n_g") >= min_group))
    tot = (per_grp.group_by(["contig", "start", "end"])
                  .agg(pl.col("n_g").sum().alias("n"), pl.col("s_g").sum().alias("s"),
                       pl.col("sq_g").sum().alias("sq"), pl.len().alias("k"),
                       (pl.col("n_g") * pl.col("m_g") ** 2).sum().alias("wm2")))
    return (tot.with_columns((pl.col("sq") - pl.col("s") ** 2 / pl.col("n")).alias("ss_total"),
                             (pl.col("wm2") - pl.col("s") ** 2 / pl.col("n")).alias("ss_between"))
               .with_columns((pl.col("s") / pl.col("n")).alias("mean_val"))
               .with_columns(pl.when((pl.col("ss_total") > 1e-12) & (pl.col("k") >= 2)
                                     & (pl.col("n") >= MIN_HAP))
                               .then(pl.col("ss_between") / pl.col("ss_total"))
                               .otherwise(None).alias("dst"))
               # zero variance is UNDEFINED, and which kind matters: everyone clean is the
               # opposite finding from everyone distorted, and pooling them into one null
               # would hide the loci where the reference fails for the entire cohort.
               # two-sided here too: a bin where every haplotype is equally DEPLETED is
               # "invariant_distorted", not "invariant_clean". No-op on non-negative metrics.
               .with_columns(
                   pl.when(pl.col("ss_total") > 1e-12).then(pl.lit("variable"))
                     .when(pl.col("mean_val").abs() >= HI).then(pl.lit("invariant_distorted"))
                     .otherwise(pl.lit("invariant_clean")).alias("invariance")))


def _roll(d: pl.DataFrame) -> pl.DataFrame:
    """The whole per-interval computation on one eager slice (one contig, or everything).

    Every group key here contains (contig, start, end), so calling this once per contig and
    concatenating gives exactly the rows a single call over the genome gives. Only the peak
    memory differs -- and that is the point (see PER-CONTIG below)."""
    d = _indicators(d)
    val = partition(d, "y", MIN_GROUP).select(
        "contig", "start", "end", pl.col("n").alias("n_hap"), pl.col("k").alias("n_clusters"),
        pl.col("mean_val").alias("mean_leakage"), pl.col("dst").alias("dst_value"),
        pl.col("invariance"))

    pres = partition(d, "p", MIN_GROUP).select(
        "contig", "start", "end", pl.col("mean_val").alias("frac_hap_distorted"),
        pl.col("dst").alias("dst_presence"), pl.col("invariance").alias("invariance_presence"))

    # SEVERITY is magnitude away from expectation, so both the subset and the partitioned value
    # use |y|. On a signed metric, partitioning the raw y among |y| >= HI would mix +2 and -2
    # into one group and report their spread as ancestry structure. No-op on non-negative.
    dd = d.filter(pl.col("absy") >= HI)
    mag = partition(dd, "absy", MIN_GROUP).filter(pl.col("n") >= MIN_DIST).select(
        "contig", "start", "end", pl.col("n").alias("n_distorted"),
        pl.col("dst").alias("dst_magnitude"))

    # per-cluster mean of the raw metric, so a hit says WHICH ancestry is affected, not merely
    # that ancestry matters. Wide on cluster because there are only four.
    means = (d.group_by(["contig", "start", "end", "cluster"])
              .agg(pl.col("y").mean().alias("mean_y"), pl.len().alias("n"))
              .filter(pl.col("n") >= MIN_GROUP)
              .pivot(values="mean_y", index=["contig", "start", "end"], on="cluster",
                     aggregate_function="first"))

    return (val.join(pres, on=["contig", "start", "end"], how="left")
               .join(mag, on=["contig", "start", "end"], how="left")
               .join(means, on=["contig", "start", "end"], how="left"))


# PER-CONTIG, NOT ONE GIANT COLLECT (2026-09-08). The first version did
#     d = lf.select(...).collect()
# over the whole cohort: at 456 haplotypes that is 1.22e9 (haplotype, bin) rows materialised
# at once -- 336 GB on a 400 G node -- and then eager group_bys on top. polars 1.8.2 in that
# regime is not trustworthy: is_strong SEGFAULTED at 5:49 (46708715); is_distorted (46708712)
# finished but emitted an `invariance` class of None out of a when/then/OTHERWISE chain that
# cannot produce null, and all three completed tables reported 4,190,243 reference intervals
# where GRCh38's autosomes hold ~2.88M 1 kb bins. The same failure class segfaulted the
# cohort.py declaration check on 2026-09-01. Every group key here contains contig, so a
# per-contig loop is the same computation with a bounded peak (~1/22 of the rows).
# --no-chunk keeps the old path for the chunked-vs-unchunked validation only.
BASE_COLS = ["contig", "start", "end", "n_hap", "n_clusters", "mean_leakage", "dst_value",
             "invariance", "frac_hap_distorted", "dst_presence", "invariance_presence",
             "n_distorted", "dst_magnitude"]
if CHUNK:
    # contigs discovered per file (bounded), never from the concatenated frame
    seen = set()
    for f in files:
        seen |= set(pl.scan_parquet(f).select("contig").unique().collect()["contig"].to_list())
    contigs = sorted(c for c in seen if c is not None and c not in SEX_CHROM
                     and (not CHROMS or c in CHROMS))
    parts, n_obs = [], 0
    for c in contigs:
        d = sel.filter(pl.col("contig") == c).collect()
        n_obs += d.height
        r = _roll(d)
        parts.append(r)
        print(f"  {c:>6s}: {d.height:>13,} observations -> {r.height:>9,} intervals", flush=True)
    print(f"  {n_obs:,} (haplotype, bin) observations over {len(contigs)} contigs", flush=True)
    # a contig missing one of the four clusters lacks that pivot column; diagonal concat fills
    # it with null, which is the correct statement for that contig
    res = pl.concat(parts, how="diagonal_relaxed")
else:
    d = sel.collect()
    print(f"  {d.height:,} (haplotype, bin) observations (single pass)", flush=True)
    res = _roll(d)

cluster_cols = sorted(c for c in res.columns if c not in BASE_COLS)
res = res.select(BASE_COLS + cluster_cols).sort(["contig", "start"])
res.write_parquet(OUT)

print(f"\n{res.height:,} reference intervals\n")
print("INVARIANCE on the raw metric -- what the undefined cases actually are:")
for r in res.group_by("invariance").len().sort("len", descending=True).iter_rows(named=True):
    cls = r["invariance"]
    if cls is None:
        # `invariance` comes from a when/then/OTHERWISE chain and cannot be null. If it is,
        # the group_by that produced it was corrupted (seen once: 46708712, a 1.2e9-row eager
        # collect). Say so loudly instead of dying in an f-string after the table is written.
        print(f"  !! {r['len']:,} intervals with invariance == NULL -- impossible by "
              f"construction; treat this table as CORRUPT", flush=True)
        continue
    sub = res.filter(pl.col("invariance") == cls)
    m = sub["mean_leakage"].mean()
    print(f"  {cls:22s} {r['len']:10,d} ({100*r['len']/res.height:5.2f}%)  "
          f"mean leakage {m if m is None else round(m, 4)}")
print("\nINVARIANCE on the distortion indicator:")
for r in res.filter(pl.col("invariance_presence").is_not_null()) \
            .group_by("invariance_presence").len().sort("len", descending=True).iter_rows(named=True):
    print(f"  {r['invariance_presence']:22s} {r['len']:10,d}")

for col in ("dst_value", "dst_presence", "dst_magnitude"):
    ok = res.filter(pl.col(col).is_not_null())
    print(f"\n{col}: {ok.height:,} intervals scored")
    if ok.height:
        q = ok[col].quantile
        print(f"  median {ok[col].median():.4f}  p90 {q(0.90):.4f}  p99 {q(0.99):.4f}  "
              f"max {ok[col].max():.4f}")
        for t in (0.30, 0.50):
            print(f"  >= {t:.2f} : {ok.filter(pl.col(col) >= t).height:,}")
print(f"\n-> {OUT}")
