"""Prove that dropping chrX/chrY from the pCLAI arm changes no existing D_ST number.

The claim is: every chrX/chrY bin, in every one of the 192 prep files, has a NULL ancestry
cluster -- so `pclai_dst.py`'s `cluster.is_not_null()` filter already removed all of them, and
the explicit drop added 2026-09-05 is a statement of intent rather than a change of result.

That claim was formed from three haplotypes. Three is a sample, not a proof, and the whole
point of making the exclusion explicit is that it stops being something nobody checked. So:
check all of them, and fail loudly if even one bin contradicts it.

Also reports chrM, which is NOT being dropped -- Juan did not ask for it, and the standing rule
is to exclude only what was asked for. It contributes nothing for the same reason (no ancestry
call), and that is worth stating rather than leaving as another silent coincidence.

Usage: pclai_sexdrop_verify.py <prep_dir>
"""
import glob
import os
import sys

import polars as pl

PREP = sys.argv[1].rstrip("/")
SEX = ["chrX", "chrY"]

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
if not files:
    raise SystemExit(f"no *.pclai_metrics.parquet in {PREP}")
print(f"{len(files)} prep files\n", flush=True)

lf = pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")

summary = (lf.with_columns(
                pl.when(pl.col("contig").is_in(SEX)).then(pl.col("contig"))
                  .when(pl.col("contig") == "chrM").then(pl.lit("chrM"))
                  .when(pl.col("contig").is_null()).then(pl.lit("<null contig>"))
                  .otherwise(pl.lit("autosome")).alias("grp"))
             .group_by("grp")
             .agg(pl.len().alias("rows"),
                  pl.col("cluster").is_not_null().sum().alias("with_ancestry"),
                  pl.col("is_definitional").sum().alias("definitional"))
             .sort("grp")
             .collect())

print(f"{'group':16s} {'(hap,bin) rows':>16s} {'with ancestry':>15s} {'definitional':>14s}")
print("-" * 66)
for g, n, a, d in summary.iter_rows():
    print(f"{g:16s} {n:>16,} {a:>15,} {d:>14,}")

offenders = summary.filter(pl.col("grp").is_in(SEX) & (pl.col("with_ancestry") > 0))
print()
if offenders.height:
    print("!! CLAIM IS FALSE. These sex-chromosome rows DO carry an ancestry call, so dropping")
    print("!! chrX/chrY CHANGES existing D_ST results and stage B must be re-run:")
    print(offenders)
    # name the haplotypes, so the re-run is scoped rather than blanket
    bad = (lf.filter(pl.col("contig").is_in(SEX) & pl.col("cluster").is_not_null())
             .group_by("assembly", "contig").agg(pl.len().alias("n"))
             .sort("n", descending=True).collect())
    print(bad)
    raise SystemExit(1)

nsex = summary.filter(pl.col("grp").is_in(SEX))["rows"].sum()
print(f"VERIFIED across all {len(files)} haplotypes: {nsex:,} chrX/chrY (haplotype, bin) rows,")
print("ZERO with an ancestry call. pclai_dst.py's cluster.is_not_null() filter already removed")
print("every one of them, so the explicit drop is a no-op on the existing tables and stage B")
print("does NOT need re-running. The change makes the exclusion stated, not different.")

chrm = summary.filter(pl.col("grp") == "chrM")
if chrm.height:
    n, a = int(chrm["rows"][0]), int(chrm["with_ancestry"][0])
    print(f"\nchrM, NOT dropped (not asked for): {n:,} rows, {a:,} with an ancestry call"
          f"{' -- contributes nothing, same reason' if a == 0 else ' -- DOES contribute'}")
