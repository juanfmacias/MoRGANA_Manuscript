"""Does group-size composition explain why observed D_ST falls BELOW the null at sparse bins?

THE OBSERVATION (job 46606176). The obs/null median ratio is monotone in n_hap -- 2.34, 2.08,
1.11, 0.74, 0.64, 0.55 -- crossing 1 near n_hap 120. Below that the observed distribution sits
UNDER the permutation null, which a valid null does not do systematically.

THE HYPOTHESIS. `--min-group 3` drops any ancestry group with fewer than 3 haplotypes at a bin,
and both SS_between and SS_total are then computed over what survives. At a sparse bin the real
label vector may be lopsided -- {90,5,3,2} -> two groups survive -- while a track permutation
draws labels roughly in cohort proportion -- {44,32,16,8} -> four survive. More surviving group
means, more between-group variance, and a different denominator too. So the null would be
compared against a bin that is structurally not the same bin.

Note SS_total is NOT invariant here. It is computed over the SURVIVING observations, so if
permutation changes which groups clear --min-group it changes the denominator as well as the
numerator. That is why this has to be measured rather than reasoned about.

THE TEST, in two parts:
  (a) DOES THE STRUCTURE DIFFER?  k (surviving groups), n (surviving observations) and the
      evenness of the group-size vector, observed vs permuted, per stratum. If permutation does
      not change these, the hypothesis is dead.
  (b) DOES IT EXPLAIN THE GAP?   the decisive one. Recompute the obs/null comparison MATCHED on
      (k, n decile, evenness bin). If the gap closes when the structure is held fixed, group
      composition explains it. If the gap survives matching, it does not and something else is
      going on.

Evenness is the effective number of groups, 1/sum(p_g^2) over surviving groups -- 1.0 when one
group holds everything, k when all are equal.

Usage: pclai_null_groupsize.py <prep_dir> <observed.parquet> <out_prefix>
         [--metric NAME] [--reps 40] [--seed 12345] [--per-stratum 8000]
"""
import glob
import sys

import numpy as np
import polars as pl

PREP = sys.argv[1].rstrip("/")
OBS = sys.argv[2]
PREFIX = sys.argv[3]


def _arg(f, d, c=float):
    return c(sys.argv[sys.argv.index(f) + 1]) if f in sys.argv else d


METRIC = sys.argv[sys.argv.index("--metric") + 1] if "--metric" in sys.argv \
    else "ref_align_source_leakage"
REPS = _arg("--reps", 40, int)
SEED = _arg("--seed", 12345, int)
PER = _arg("--per-stratum", 8000, int)
MIN_HAP, MIN_GROUP = 20, 3
SEX = ["chrX", "chrY"]
KEY = ["contig", "start", "end"]

# the ladder that shows the monotone trend: two strata where the null behaves, three where it
# does not. Including the good ones is the control -- whatever explains the bad strata must
# NOT be present in the good ones.
LADDER = ["50-79|k4", "80-119|k4", "120-159|k4", "160-184|k4", "185+|k4"]


def nhap_bin(col):
    return (pl.when(col < 30).then(pl.lit("20-29"))
              .when(col < 50).then(pl.lit("30-49"))
              .when(col < 80).then(pl.lit("50-79"))
              .when(col < 120).then(pl.lit("80-119"))
              .when(col < 160).then(pl.lit("120-159"))
              .when(col < 185).then(pl.lit("160-184"))
              .otherwise(pl.lit("185+")).alias("nhap_bin"))


obs = (pl.read_parquet(OBS, columns=KEY + ["n_hap", "n_clusters", "dst_value"])
         .filter(pl.col("dst_value").is_not_null())
         .with_columns(nhap_bin(pl.col("n_hap")))
         .with_columns((pl.col("nhap_bin") + pl.lit("|k") +
                        pl.col("n_clusters").cast(pl.Utf8)).alias("stratum"))
         .filter(pl.col("stratum").is_in(LADDER)))
print(f"{obs.height:,} scored intervals in the {len(LADDER)} ladder strata", flush=True)

rng = np.random.default_rng(SEED)
sample = pl.concat([sub.sample(n=min(PER, sub.height), seed=SEED, shuffle=True)
                      .select(KEY + ["stratum"])
                    for _, sub in obs.group_by("stratum")])
print(f"sampled {sample.height:,} intervals\n", flush=True)

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
d = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
       .filter(~pl.col("contig").is_in(SEX) | pl.col("contig").is_null())
       .filter(pl.col("cluster").is_not_null() & pl.col(METRIC).is_not_null()
               & ~pl.col("is_definitional"))
       .join(sample.lazy(), on=KEY, how="semi")
       .select(KEY + ["assembly", "cluster", pl.col(METRIC).alias("y")])
       .collect())
bins = d.select(KEY).unique().with_row_index("bid")
d = d.join(bins, on=KEY, how="left").select("bid", "assembly", "cluster", "y")
strat = bins.join(sample, on=KEY, how="left").select("bid", "stratum")
print(f"{d.height:,} (haplotype, bin) rows\n", flush=True)

haps = sorted(d["assembly"].unique().to_list())
H = len(haps)
vals = d.select("bid", "assembly", "y")
trk = d.select("bid", "assembly", "cluster")


def profile(df):
    """Per bin: dst, plus the group-size structure it was computed from."""
    g = (df.group_by(["bid", "cluster"])
           .agg(pl.len().alias("n_g"), pl.col("y").mean().alias("m_g"),
                (pl.col("y") ** 2).sum().alias("sq_g"), pl.col("y").sum().alias("s_g"))
           .filter(pl.col("n_g") >= MIN_GROUP))
    t = (g.group_by("bid")
          .agg(pl.col("n_g").sum().alias("n"), pl.col("s_g").sum().alias("s"),
               pl.col("sq_g").sum().alias("sq"), pl.len().alias("k"),
               (pl.col("n_g") * pl.col("m_g") ** 2).sum().alias("wm2"),
               (pl.col("n_g") ** 2).sum().alias("sumsq_ng"),
               pl.col("n_g").max().alias("max_ng")))
    return (t.with_columns((pl.col("sq") - pl.col("s") ** 2 / pl.col("n")).alias("ss_tot"),
                           (pl.col("wm2") - pl.col("s") ** 2 / pl.col("n")).alias("ss_bet"))
             .with_columns(pl.when((pl.col("ss_tot") > 1e-12) & (pl.col("k") >= 2)
                                   & (pl.col("n") >= MIN_HAP))
                             .then(pl.col("ss_bet") / pl.col("ss_tot"))
                             .otherwise(None).alias("dst"),
                           # effective number of groups: 1 / sum(p_g^2)
                           (pl.col("n") ** 2 / pl.col("sumsq_ng")).alias("eff_k"),
                           (pl.col("max_ng") / pl.col("n")).alias("max_frac"))
             .select("bid", "dst", "n", "k", "eff_k", "max_frac", "ss_tot", "ss_bet"))


def derangement(n, rng):
    while True:
        p = rng.permutation(n)
        if not np.any(p == np.arange(n)):
            return p


o = profile(d).join(strat, on="bid", how="left").filter(pl.col("dst").is_not_null())
print(f"observed: {o.height:,} bins profiled", flush=True)

parts = []
for r in range(REPS):
    perm = derangement(H, rng)
    remap = dict(zip(haps, [haps[i] for i in perm]))
    pm = (trk.with_columns(pl.col("assembly").replace_strict(remap).alias("assembly"))
             .join(vals, on=["bid", "assembly"], how="inner"))
    parts.append(profile(pm).join(strat, on="bid", how="left")
                 .filter(pl.col("dst").is_not_null()))
    if (r + 1) % 10 == 0:
        print(f"  replicate {r+1}/{REPS}", flush=True)
p = pl.concat(parts)
print(f"permuted: {p.height:,} bin-replicates\n", flush=True)

# ---------------------------------------------------------------- (a) does structure differ?
print("=" * 100)
print("(a) DOES PERMUTATION CHANGE THE GROUP-SIZE STRUCTURE?")
print("=" * 100)
print(f"{'stratum':12s} {'k obs':>7s} {'k perm':>7s} | {'eff_k obs':>10s} {'eff_k perm':>11s} "
      f"| {'max_frac obs':>13s} {'perm':>7s} | {'n obs':>7s} {'n perm':>7s}")
rows = []
for st in LADDER:
    oo, pp = o.filter(pl.col("stratum") == st), p.filter(pl.col("stratum") == st)
    if not oo.height or not pp.height:
        continue
    rows.append(dict(stratum=st,
                     k_obs=oo["k"].mean(), k_perm=pp["k"].mean(),
                     effk_obs=oo["eff_k"].mean(), effk_perm=pp["eff_k"].mean(),
                     maxfrac_obs=oo["max_frac"].mean(), maxfrac_perm=pp["max_frac"].mean(),
                     n_obs=oo["n"].mean(), n_perm=pp["n"].mean(),
                     dst_obs=oo["dst"].median(), dst_perm=pp["dst"].median()))
    r = rows[-1]
    print(f"{st:12s} {r['k_obs']:>7.3f} {r['k_perm']:>7.3f} | {r['effk_obs']:>10.3f} "
          f"{r['effk_perm']:>11.3f} | {r['maxfrac_obs']:>13.3f} {r['maxfrac_perm']:>7.3f} "
          f"| {r['n_obs']:>7.1f} {r['n_perm']:>7.1f}")
pl.DataFrame(rows).write_csv(f"{PREFIX}_structure.tsv", separator="\t")

# ---------------------------------------------------------------- (b) does it explain the gap?
print()
print("=" * 100)
print("(b) MATCHED ON STRUCTURE — does the gap survive holding (k, n decile, eff_k bin) fixed?")
print("=" * 100)


def cells(df):
    return df.with_columns(
        (pl.col("n") / 10).floor().cast(pl.Int32).alias("ndec"),
        (pl.col("eff_k") * 4).round().cast(pl.Int32).alias("ekb"))


oc, pc = cells(o), cells(p)
print(f"{'stratum':12s} {'raw ratio':>10s} {'matched ratio':>14s} {'cells':>7s} "
      f"{'obs in matched':>15s}  verdict")
out = []
for st in LADDER:
    oo, pp = oc.filter(pl.col("stratum") == st), pc.filter(pl.col("stratum") == st)
    if not oo.height or not pp.height:
        continue
    raw = oo["dst"].median() / pp["dst"].median()
    # keep only cells present on BOTH sides, then compare within cell and pool by obs weight
    ok = (oo.group_by("k", "ndec", "ekb").agg(pl.col("dst").median().alias("o"),
                                              pl.len().alias("w")))
    pk = (pp.group_by("k", "ndec", "ekb").agg(pl.col("dst").median().alias("pm"),
                                              pl.len().alias("wp")))
    m = ok.join(pk, on=["k", "ndec", "ekb"], how="inner").filter(pl.col("wp") >= 20)
    if not m.height:
        continue
    mo = (m["o"] * m["w"]).sum() / m["w"].sum()
    mp = (m["pm"] * m["w"]).sum() / m["w"].sum()
    matched = mo / mp if mp else float("nan")
    cov = 100 * m["w"].sum() / oo.height
    moved = (matched - raw) / abs(raw - 1) if raw != 1 else float("nan")
    if raw < 1 and matched >= 0.95:
        v = "GAP CLOSES — group size explains it"
    elif raw < 1 and matched > raw + 0.5 * (1 - raw):
        v = "gap shrinks a lot — group size is most of it"
    elif raw < 1:
        v = "!! gap SURVIVES — group size does NOT explain it"
    else:
        v = "control: null was already well behaved here"
    print(f"{st:12s} {raw:>10.2f} {matched:>14.2f} {m.height:>7,} {cov:>14.1f}%  {v}")
    out.append(dict(stratum=st, raw_ratio=raw, matched_ratio=matched,
                    n_cells=m.height, pct_obs_covered=cov))
pl.DataFrame(out).write_csv(f"{PREFIX}_matched.tsv", separator="\t")
print(f"\n-> {PREFIX}_structure.tsv, {PREFIX}_matched.tsv")
print("\nRatio is observed/null on the median dst. Raw uses every bin; matched compares only")
print("within identical (k, n decile, effective-k) cells, so any difference that remains is")
print("NOT attributable to the group-size structure.")
