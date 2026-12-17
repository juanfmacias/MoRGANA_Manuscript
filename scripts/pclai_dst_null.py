"""Permutation null for D_ST: is an interval's ancestry differentiation more than chance?

Juan, 2026-09-05, after seeing the exploration: *"the permutation null is a decision, to make
an informed decision we first need to sanity check/explore the results."* This is that
decision, and the exploration is what shaped it.

WHAT IS PERMUTED, AND WHY THAT AND NOT SOMETHING ELSE
-----------------------------------------------------
Per replicate, one global permutation of the 194 haplotypes reassigns each haplotype's ENTIRE
ancestry track to another haplotype. Haplotype h keeps its own distortion values everywhere;
it borrows haplotype pi(h)'s ancestry calls everywhere.

That choice follows from two facts the exploration established, and a third from the ELN:

  * ANCESTRY IS SPATIALLY AUTOCORRELATED. pCLAI windows are ~100 kb and bins are 1 kb, so
    ~100 adjacent bins inherit one label (ELN, "What this does NOT establish": *"A permutation
    null would have to shuffle at WINDOW level, not bin level"*). Moving a whole track carries
    that structure intact -- stronger than window-level shuffling, which would still break the
    correlation BETWEEN windows.
  * HAPLOTYPES ARE NOT EXCHANGEABLE OBSERVATIONS. A haplotype with globally elevated distortion
    is elevated at every interval. Shuffling labels within an interval independently would
    destroy that and give an anticonservative null. Moving the track keeps each haplotype's
    whole distortion profile welded to it.
  * THE UNIT IS THE HAPLOTYPE (Juan, 2026-08-15), so the haplotype is what gets permuted.

The null hypothesis is therefore exactly: *the pairing between a haplotype's distortion and
its own local ancestry is arbitrary.* Everything else -- the spatial structure of ancestry, the
per-haplotype distortion level, the group sizes, the value distribution at each interval -- is
held fixed.

A DERANGEMENT is used (no haplotype keeps its own track). With 194 haplotypes a plain
permutation leaves ~1 fixed point on average, which would leak a little true signal into the
null; excluding them costs nothing.

STRATIFIED ON THE REALIZED (k, n) OF EACH DRAW -- NOT ON THE OBSERVED BIN IT CAME FROM
--------------------------------------------------------------------------------------
D_ST is computed from whatever survives `--min-group 3`: `n` observations in `k` groups. Those
are exactly the `n_hap` and `n_clusters` columns of the observed table. A null draw must be
compared against observed values computed from the SAME (k, n), so each draw is filed under ITS
OWN realized (k, n), not under the stratum of the observed interval that generated it.

The first version of this script filed draws by the observed bin's stratum, and that was wrong
in a way that inverted the result (job 46606176: obs/null median ratio 0.75, 0.64, 0.55 in the
sparse strata -- the observed distribution sitting BELOW its own null, which no valid null does
systematically). Diagnosed 2026-09-05, job 46607298: permutation scatters a bin's haplotypes
across the four clusters so that groups which cleared the 3-haplotype floor no longer do, and
the surviving sample COLLAPSES -- mean n 66.2 -> 26.2 at n_hap 50-79, 101.2 -> 52.8 at 80-119,
against 191.1 -> 188.3 at 185+. Group SHAPE barely moves (effective-k 3.077 -> 2.813, max group
fraction 0.437 -> 0.471); it is the sample size that goes. So the null was being built from ~26
observations and compared to an observed value built from ~66, and the small-sample inflation
of a variance ratio did the rest.

Matching on (k, n) closes the gap and -- the part that makes it an explanation rather than a
story -- leaves the strata that were already well behaved untouched: 0.75 -> 1.28 where it was
broken, 2.10 -> 2.08 and 2.40 -> 2.45 in the controls.

n bins are 10 wide. Strata with fewer than MIN_NULL draws are left UNSCORED.

SAMPLED INTERVALS, FULL-GENOME PERMUTATIONS. The permutation is global (one pi per replicate,
applied everywhere), but the null distribution is accumulated over a stratified SAMPLE of
intervals -- permuting all 2.7M x 194 rows x R replicates is not affordable and buys nothing:
what is needed is a well-resolved ECDF per stratum, not a per-interval null. Every observed
interval is then scored against its own stratum's ECDF.

WHAT IT DOES NOT DO. It does not make neighbouring intervals independent -- ~100 adjacent bins
share an ancestry label, so the q-values are not 100 independent tests. Treat a run of
significant bins as ONE finding, not a hundred.

EMITS  cohort.dst_null.<metric>.parquet   per interval: dst_value, stratum, p_emp, q_bh
       cohort.dst_nulldist.<metric>.tsv   binned null distribution, per stratum
       cohort.dst_nullsummary.<metric>.tsv  observed vs null quantiles, per stratum

Usage: pclai_dst_null.py <prep_dir> <observed.parquet> <out_prefix>
         [--metric NAME] [--reps 100] [--seed 12345] [--sample-cap 40000]
         [--hi 0.5] [--min-hap 20] [--min-group 3]
"""
import glob
import os
import sys

import numpy as np
import polars as pl

PREP = sys.argv[1].rstrip("/")
OBS = sys.argv[2]
PREFIX = sys.argv[3]


def _arg(flag, default, cast=float):
    return cast(sys.argv[sys.argv.index(flag) + 1]) if flag in sys.argv else default


METRIC = sys.argv[sys.argv.index("--metric") + 1] if "--metric" in sys.argv \
    else "ref_align_source_leakage"
REPS = _arg("--reps", 100, int)
SEED = _arg("--seed", 12345, int)
CAP = _arg("--sample-cap", 40000, int)
HI = _arg("--hi", 0.5)
MIN_HAP = _arg("--min-hap", 20, int)
MIN_GROUP = _arg("--min-group", 3, int)
# --quantity value|presence (2026-09-08, Juan: "run the presence null for leakage"). presence
# permutes the SAME tracks but partitions the two-sided distorted indicator |y| >= HI instead of
# y, and checks itself against the table's dst_presence. n, k and the caliper are unchanged
# because the indicator is defined wherever y is. Output column is named dst_presence so a
# reader can never mistake it for the value D_ST.
QTY = sys.argv[sys.argv.index("--quantity") + 1] if "--quantity" in sys.argv else "value"
assert QTY in ("value", "presence"), QTY
OBSCOL = "dst_presence" if QTY == "presence" else "dst_value"
SEX = ["chrX", "chrY"]
KEY = ["contig", "start", "end"]

print(f"metric={METRIC}  quantity={QTY} ({OBSCOL})  reps={REPS}  seed={SEED}  sample-cap={CAP}/stratum", flush=True)


NW = 10           # n bin width


def stratum_of(ncol, kcol):
    """The stratum a D_ST value belongs to: its own realized (k, n), n in 10-wide bins.

    Applied to the OBSERVED (n_hap, n_clusters) and, identically, to each permuted draw's own
    (n, k). Filing a draw under the observed bin's stratum instead of its own is the bug this
    replaces -- see the module docstring."""
    lo = (ncol // NW * NW).cast(pl.Int64)
    return (pl.lit("n") + lo.cast(pl.Utf8) + pl.lit("-") + (lo + NW - 1).cast(pl.Utf8)
            + pl.lit("|k") + kcol.cast(pl.Utf8)).alias("stratum")


# ---------------------------------------------------------------- observed
obs = (pl.read_parquet(OBS, columns=KEY + ["n_hap", "n_clusters", OBSCOL])
         .rename({OBSCOL: "dst_value"})       # internal name; renamed back on output
         .filter(pl.col("dst_value").is_not_null())
         .with_columns(stratum_of(pl.col("n_hap"), pl.col("n_clusters"))))
print(f"{obs.height:,} scored intervals in {OBS}", flush=True)
print(obs.group_by("stratum").len().sort("len", descending=True))

# ---------------------------------------------------------------- sample intervals
rng = np.random.default_rng(SEED)
parts = []
for st, sub in obs.group_by("stratum"):
    st = st[0] if isinstance(st, tuple) else st
    n = min(CAP, sub.height)
    parts.append(sub.sample(n=n, seed=SEED, shuffle=True).select(KEY + ["stratum"]))
sample = pl.concat(parts)
print(f"\nsampled {sample.height:,} intervals across {sample['stratum'].n_unique()} strata",
      flush=True)

# ---------------------------------------------------------------- load those rows
files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
lf = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
        .filter(~pl.col("contig").is_in(SEX) | pl.col("contig").is_null())
        .filter(pl.col("cluster").is_not_null() & pl.col(METRIC).is_not_null()
                & ~pl.col("is_definitional"))
        .join(sample.lazy(), on=KEY, how="semi")
        .select(KEY + ["assembly", "cluster", pl.col(METRIC).alias("y")]))
d = lf.collect()
if QTY == "presence":
    d = d.with_columns((pl.col("y").abs() >= HI).cast(pl.Float64).alias("y"))
print(f"{d.height:,} (haplotype, bin) rows for the sampled intervals", flush=True)

# integer bin id, so the per-replicate join is on two small integer columns
bins = d.select(KEY).unique().with_row_index("bid")
d = d.join(bins, on=KEY, how="left").select("bid", "assembly", "cluster", "y")

haps = sorted(d["assembly"].unique().to_list())
H = len(haps)
print(f"{H} haplotypes carry the permutation\n", flush=True)

vals = d.select("bid", "assembly", "y")
trk = d.select("bid", "assembly", "cluster")


def partition_dst(df, val):
    """SS_between/SS_total per bid. Same formula as pclai_dst.py, same guards."""
    per_grp = (df.group_by(["bid", "cluster"])
                 .agg(pl.len().alias("n_g"), pl.col(val).mean().alias("m_g"),
                      (pl.col(val) ** 2).sum().alias("sq_g"), pl.col(val).sum().alias("s_g"))
                 .filter(pl.col("n_g") >= MIN_GROUP))
    tot = (per_grp.group_by("bid")
                  .agg(pl.col("n_g").sum().alias("n"), pl.col("s_g").sum().alias("s"),
                       pl.col("sq_g").sum().alias("sq"), pl.len().alias("k"),
                       (pl.col("n_g") * pl.col("m_g") ** 2).sum().alias("wm2")))
    return (tot.with_columns((pl.col("sq") - pl.col("s") ** 2 / pl.col("n")).alias("ss_total"),
                             (pl.col("wm2") - pl.col("s") ** 2 / pl.col("n")).alias("ss_bet"))
               .with_columns(pl.when((pl.col("ss_total") > 1e-12) & (pl.col("k") >= 2)
                                     & (pl.col("n") >= MIN_HAP))
                               .then(pl.col("ss_bet") / pl.col("ss_total"))
                               .otherwise(None).alias("dst"))
               # n and k travel WITH the value: a draw is filed by the structure it was
               # actually computed from, never by the structure of the bin it came from.
               .select("bid", "dst", "n", "k"))


def derangement(n, rng):
    """Random permutation with no fixed point. Resample until clean -- ~1/e of draws pass."""
    while True:
        p = rng.permutation(n)
        if not np.any(p == np.arange(n)):
            return p


# sanity: the unpermuted partition must reproduce the observed dst_value on these intervals.
# If it does not, the null is being built with a different statistic than the one it scores.
chk = (partition_dst(d, "y").join(bins, on="bid", how="left")
       .join(obs.select(KEY + ["dst_value"]), on=KEY, how="inner"))
chk = chk.with_columns((pl.col("dst") - pl.col("dst_value")).abs().alias("d"))
dd = chk["d"]
print(f"\nIDENTITY CHECK: unpermuted partition vs observed {OBSCOL}, {chk.height:,} sampled "
      f"intervals")
for q in (0.5, 0.9, 0.99, 0.999, 1.0):
    print(f"   |delta| p{q*100:<6g} {dd.quantile(q) if q < 1 else dd.max():.3e}")
n_big = chk.filter(pl.col("d") > 1e-3).height

# TOLERANCE, and why it is not 1e-9.
#
# This reproduces pclai_dst.py's formula exactly, but over a different set of rows in a
# different order, so the sums land in different floating-point positions. That formula is
# `ss = sq - s**2/n` -- CATASTROPHIC CANCELLATION. At the median interval the 194 haplotypes
# are nearly identical (median dst_value 0.028), so sq and s**2/n nearly cancel and D_ST is a
# quotient of two small differences of large sums. Agreement to ~1e-6 absolute is what that
# formula can deliver; demanding 1e-9 tests the summation order, not the statistic.
#
# 1e-3 is the threshold that would actually matter: D_ST runs 0 to 1 with p99 ~0.27, so a
# discrepancy above 1e-3 could move an interval's rank or its side of a q-value cut. Anything
# below it cannot.
if n_big:
    raise SystemExit(
        f"IDENTITY CHECK FAILED -- {n_big:,} intervals differ by more than 1e-3. That is "
        f"large enough to move ranks, so the null is not being built against the observed "
        f"statistic. Refusing to continue.")
print(f"   PASS: 0 intervals differ by more than 1e-3 (see the note in the source on why the "
      f"tolerance is not tighter)\n", flush=True)

# ---------------------------------------------------------------- permutations
draws = []
for r in range(REPS):
    perm = derangement(H, rng)
    remap = dict(zip(haps, [haps[i] for i in perm]))
    permuted = (trk.with_columns(pl.col("assembly").replace_strict(remap).alias("assembly"))
                   .join(vals, on=["bid", "assembly"], how="inner"))
    nd = (partition_dst(permuted, "y")
            .filter(pl.col("dst").is_not_null())
            # THE KEY CHANGE: stratum from the draw's OWN realized (n, k), not from `strat`
            # (the observed bin's stratum). Permutation collapses n at sparse bins, so a draw
            # that started life at an n=66 bin may be an n=26 draw, and it must be compared
            # against observed n=26 values, not observed n=66 values.
            .select("n", "k", pl.col("dst").alias("null_dst")))
    draws.append(nd)
    if (r + 1) % 10 == 0 or r == 0:
        print(f"  replicate {r+1}/{REPS}: {nd.height:,} null values", flush=True)
null = pl.concat(draws)
print(f"\n{null.height:,} null D_ST values total\n", flush=True)

# ---------------------------------------------------------------- empirical p, per stratum
# p = (1 + #{null >= observed}) / (1 + N_stratum). The +1 is Phipson-Smyth: a permutation
# p-value of exactly 0 is not attainable and claiming it overstates the evidence.
# MINIMUM NULL DRAWS. A stratum with a handful of permuted values cannot produce a p-value
# worth printing -- with n_null = 1 the only attainable p are 0.5 and 1.0. Those strata get a
# NULL p, not a fabricated one, and are named in the summary. They are small on purpose: at a
# bin where few haplotypes are present, most permuted replicates fail the k>=2 / n>=MIN_HAP /
# n_g>=MIN_GROUP guards, which is itself a symptom of the presence-ancestry dependence
# reported below.
MIN_NULL = 1000

# CALIPER MATCH ON EXACT (k, n), NOT FIXED BINS.
#
# Fixed bins would starve the stratum that matters most. Observed n peaks near 191 while the
# permuted mean is 188 (job 46607298), so with 10-wide bins the draws generated by the densest
# observed intervals land in n180-189 while the values needing them sit in n190-199 -- the bulk
# of the genome would go unscored on a bin edge. A caliper has no edges: an observed interval
# with (k, n) is scored against every draw with the same k and n within +/- CALIPER.
CALIPER = 5

nk = (null.group_by("k", "n").agg(pl.col("null_dst").sort().alias("v"),
                                  pl.len().alias("m")))
pool = {(int(r["k"]), int(r["n"])): np.asarray(r["v"], dtype=float)
        for r in nk.iter_rows(named=True)}
print(f"null draws occupy {len(pool):,} distinct (k, n) cells; "
      f"scoring with a +/-{CALIPER} caliper on n\n", flush=True)

pieces, thin = [], []
for (kk, nn_obs), o in obs.group_by("n_clusters", "n_hap"):
    kk, nn_obs = int(kk), int(nn_obs)
    arrs = [pool[(kk, j)] for j in range(nn_obs - CALIPER, nn_obs + CALIPER + 1)
            if (kk, j) in pool]
    size = sum(a.size for a in arrs)
    if size < MIN_NULL:
        thin.append((kk, nn_obs, size, o.height))
        pieces.append(o.with_columns(pl.lit(None, dtype=pl.Float64).alias("p_emp"),
                                     pl.lit(size, dtype=pl.Int64).alias("n_null")))
        continue
    nn = np.sort(np.concatenate(arrs))
    ov = o["dst_value"].to_numpy()
    ge = nn.size - np.searchsorted(nn, ov, side="left")     # #{null >= observed}
    # Phipson-Smyth +1: a permutation p of exactly 0 is not attainable and claiming it
    # overstates the evidence.
    p = (1.0 + ge) / (1.0 + nn.size)
    pieces.append(o.with_columns(pl.Series("p_emp", p),
                                 pl.lit(int(nn.size), dtype=pl.Int64).alias("n_null")))
res = pl.concat(pieces)

if thin:
    tot_int = sum(t[3] for t in thin)
    print(f"{len(thin)} (k, n) cells had fewer than {MIN_NULL:,} matched draws -- "
          f"{tot_int:,} intervals left UNSCORED rather than given a fake p:")
    for kk, nn_obs, size, h in sorted(thin, key=lambda t: -t[3])[:12]:
        print(f"    k={kk} n={nn_obs:<4} {size:>8,} draws   {h:>8,} intervals")
    print(flush=True)

# Benjamini-Hochberg over every scored interval, all strata together
r2 = res.filter(pl.col("p_emp").is_not_null()).sort("p_emp")
m = r2.height
q = np.minimum.accumulate(
    (r2["p_emp"].to_numpy() * m / np.arange(1, m + 1))[::-1])[::-1].clip(0, 1)
r2 = r2.with_columns(pl.Series("q_bh", q))
res = res.join(r2.select(KEY + ["q_bh"]), on=KEY, how="left").sort(KEY)

out = f"{PREFIX}.parquet"
# rename ONLY in the written file; `res` keeps the internal name because the summary below still
# reads it (46741622 died here at the summary step after renaming `res` itself)
res.rename({"dst_value": OBSCOL}).write_parquet(out)
print(f"-> {out}   {res.height:,} intervals")

# ---------------------------------------------------------------- reports
nb = 400
# reporting only: give each draw a coarse label from its own (n, k) so the tables below can be
# read. Scoring itself used the caliper above, not these labels.
null = null.with_columns(stratum_of(pl.col("n"), pl.col("k")))
nulld = (null.with_columns(((pl.col("null_dst") * nb).floor() / nb).alias("left"))
             .group_by("stratum", "left").len().rename({"len": "count"}).sort("stratum", "left"))
nulld.write_csv(f"{PREFIX}_dist.tsv", separator="\t")
print(f"-> {PREFIX}_dist.tsv")

rows = []
for st in sorted(obs["stratum"].unique().to_list()):
    o = res.filter(pl.col("stratum") == st)
    nn = null.filter(pl.col("stratum") == st)["null_dst"]
    if not len(nn):
        continue
    rows.append(dict(
        stratum=st, n_intervals=o.height, n_null=len(nn),
        obs_median=o["dst_value"].median(), null_median=nn.median(),
        obs_p90=o["dst_value"].quantile(0.90), null_p90=nn.quantile(0.90),
        obs_p99=o["dst_value"].quantile(0.99), null_p99=nn.quantile(0.99),
        null_p999=nn.quantile(0.999), null_max=nn.max(),
        n_q05=o.filter(pl.col("q_bh") < 0.05).height,
        n_q01=o.filter(pl.col("q_bh") < 0.01).height))
summ = pl.DataFrame(rows)
summ.write_csv(f"{PREFIX}_summary.tsv", separator="\t")
print(f"-> {PREFIX}_summary.tsv\n")
print(summ)

tot = res.filter(pl.col("q_bh").is_not_null())
print(f"\nBH over {tot.height:,} scored intervals:")
for t in (0.20, 0.10, 0.05, 0.01):
    n = tot.filter(pl.col("q_bh") < t).height
    print(f"  q < {t:<5}: {n:>10,}  ({100*n/tot.height:6.3f}% of scored)")
print("\nNeighbouring 1 kb bins share a ~100 kb ancestry window, so a run of significant bins")
print("is ONE finding and these are not independent tests.")

# ---------------------------------------------------------------- IS THE NULL VALID HERE?
# The obs/null median ratio should not depend on n_hap. If it does, the permutation is not
# exchangeable and the null is wrong in the strata where it drifts. Print it, per stratum,
# so the answer is on the record instead of assumed.
print("\n" + "=" * 78)
print("NULL VALIDITY: observed vs null median, by stratum")
print("=" * 78)
print(f"{'stratum':14s} {'n_int':>9s} {'n_null':>10s} {'obs_med':>9s} {'null_med':>9s} "
      f"{'ratio':>7s}  read")
drift = []
for r in summ.sort("stratum").iter_rows(named=True):
    rat = r["obs_median"] / r["null_median"] if r["null_median"] else float("nan")
    if r["n_null"] < MIN_NULL:
        read = "too few null draws — unscored"
    elif rat >= 1.5:
        read = "observed well above null"
    elif rat >= 1.0:
        read = "observed at or just above null"
    else:
        read = "!! observed BELOW null — permutation not exchangeable here"
        drift.append(r["stratum"])
    print(f"{r['stratum']:14s} {r['n_intervals']:>9,} {r['n_null']:>10,} "
          f"{r['obs_median']:>9.4f} {r['null_median']:>9.4f} {rat:>7.2f}  {read}")

if drift:
    print(f"\n!! {len(drift)} strata have the observed distribution BELOW the null. A valid")
    print("   null centres the observed values when there is no signal; it does not sit above")
    print("   them systematically. The likely cause is that WHICH HAPLOTYPES ARE PRESENT at a")
    print("   bin is not independent of ancestry -- a track permutation redraws labels from")
    print("   the whole cohort, so at a sparse bin it manufactures a more balanced group")
    print("   composition than reality and inflates the between-group term. Do not quote")
    print("   q-values from these strata.")
