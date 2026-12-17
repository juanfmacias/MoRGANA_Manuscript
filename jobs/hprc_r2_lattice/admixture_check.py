"""Do the two haplotypes of an individual carry DIFFERENT local ancestry?

fata-engineer, 2026-09-01, relaying Juan: this cohort includes admixed individuals whose two
haplotypes carry different local ancestry, so aggregating haplotypes up to an individual
would destroy the signal local-ancestry work exists to measure.

That is an assertion I can turn into a measurement -- the stage A tables already carry a
per-bin cluster label per haplotype. Two things worth knowing:

  1. Do paired haplotypes DIFFER in their genome-wide cluster composition?
  2. At how many individual BINS do the two haplotypes sit in different clusters?

(2) is the one that matters: it is the count of observations that a donor-level aggregation
would have collapsed away.
"""
import glob, os, re, polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/pclai"
files = sorted(glob.glob(f"{D}/*.pclai_metrics.parquet"))
by_ind = {}
for p in files:
    asm = os.path.basename(p).replace(".pclai_metrics.parquet", "")
    ind = re.sub(r'_(hap1|hap2|mat|pat)$', '', asm)
    by_ind.setdefault(ind, []).append((asm, p))

pairs = {k: v for k, v in by_ind.items() if len(v) == 2}
print(f"individuals with both haplotypes present: {len(pairs)}\n")

diff_comp, tot_bins, tot_diff = 0, 0, 0
rows = []
for ind, ((a1, p1), (a2, p2)) in sorted(pairs.items()):
    d1 = pl.read_parquet(p1, columns=["contig", "start", "cluster"]).drop_nulls()
    d2 = pl.read_parquet(p2, columns=["contig", "start", "cluster"]).drop_nulls()
    c1 = set(d1["cluster"].unique().to_list())
    c2 = set(d2["cluster"].unique().to_list())
    j = d1.join(d2, on=["contig", "start"], how="inner", suffix="_2")
    nd = j.filter(pl.col("cluster") != pl.col("cluster_2")).height
    tot_bins += j.height; tot_diff += nd
    if c1 != c2:
        diff_comp += 1
    rows.append({"individual": ind, "bins": j.height, "discordant": nd,
                 "pct": 100.0 * nd / j.height if j.height else 0.0})

df = pl.DataFrame(rows).sort("pct", descending=True)
print(f"individuals whose two haplotypes use DIFFERENT cluster SETS: {diff_comp} / {len(pairs)}")
print(f"bins compared {tot_bins:,}   haplotypes in DIFFERENT clusters at the same bin: "
      f"{tot_diff:,} ({100*tot_diff/tot_bins:.2f}%)\n")
print("most ancestry-discordant individuals:")
print(f"  {'individual':<14} {'bins':>12} {'discordant':>12} {'pct':>7}")
for r in df.head(10).iter_rows(named=True):
    print(f"  {r['individual']:<14} {r['bins']:>12,} {r['discordant']:>12,} {r['pct']:>6.2f}%")
print("\nleast:")
for r in df.tail(5).iter_rows(named=True):
    print(f"  {r['individual']:<14} {r['bins']:>12,} {r['discordant']:>12,} {r['pct']:>6.2f}%")
n0 = df.filter(pl.col("discordant") == 0).height
print(f"\nindividuals with ZERO ancestry-discordant bins: {n0} / {len(pairs)}")
