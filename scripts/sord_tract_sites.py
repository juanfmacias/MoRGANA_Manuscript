"""Emit the SORD tract sites FATA needs for Figure 8 panel G, with the rule that defines them.

FATA, 2026-09-22: "I cannot recover that list from psv_by_cluster.tsv: 25 PSV sites in that span have c1
B_freq >= 0.2 and no threshold gives 18." She is right, and the reason is that the tract was never defined by a
CLUSTER frequency. It is defined by the two leak MODES (the 0.065 valley), recorded in the SORD stage-4 entry:

    "30 PSVs discriminate the modes (|B_freq high - low| >= 0.30); 20 of them lie in 45,068,981-45,076,979
     (exon 8 -> exon 9 -> 3' UTR)"

and the tract itself is the NESTED dose series inside that window, enumerated in the same entry:

    9  core                45,072,974-45,075,647
    12 core + 3            45,068,981, 45,070,028, 45,071,142
    18 core + 3 + 6        45,072,700-723 (x4), 45,073,670, 45,076,979

So `tract_extent` is the structure the panel should show, not a threshold anyone can re-pick. Sites are emitted
with their per-mode B frequencies so the discrimination is auditable, and the file records which of the
mode-discriminating sites in the window do NOT belong to a nested extent -- the ELN says 20 lie in the window and
then speaks of "those 18 sites", so two are expected to fall out here rather than be quietly dropped.

EMITS <region>/SORD_<win>.tract_sites.tsv
Usage: sord_tract_sites.py <region_dir> [--delta 0.30]
"""
import os
import sys

import polars as pl

R = sys.argv[1].rstrip("/")
DELTA = float(sys.argv[sys.argv.index("--delta") + 1]) if "--delta" in sys.argv else 0.30
STEM = os.path.basename(R)
LO, HI = 45068981, 45076979

# THE NESTING IS A FREQUENCY-TIER STRUCTURE, NOT A COORDINATE ONE. The stage-4 entry enumerates the extents by
# position, which reads as though the 9 core sites are a coordinate range 45,072,974-45,075,647 -- but 45,073,670
# lies INSIDE that range and the same entry lists it among the additions that take 12 to 18. Tiering by the
# high-mode B frequency resolves it and reproduces 9 / 3 / 6 exactly, with wide gaps between the tiers:
#     core   0.9256-0.9669   (9)
#     -> 12  0.8264-0.8595   (3)      gap 0.066 below core
#     -> 18  0.6281-0.6612   (6)      gap 0.165 below the 12-tier
#     none   0.3058-0.3223   (3)      gap 0.306 below the 18-tier -- these are the in-window
#                                     mode-discriminating sites that do NOT belong to the tract
# The gaps are 4-10x the within-tier spread, so the cuts are read off the data rather than chosen.
T_CORE, T_12, T_18 = 0.90, 0.75, 0.50

al = pl.read_csv(f"{R}/{STEM}.psv_alleles.tsv", separator="\t", infer_schema_length=20000,
                 schema_overrides={"allele": pl.Utf8, "ref": pl.Utf8, "alt": pl.Utf8,
                                   "A_allele": pl.Utf8, "B_allele": pl.Utf8})
print(f"psv_alleles: {al.height:,} rows, {al['pos0'].n_unique():,} sites, modes {al['mode'].unique().to_list()}", flush=True)

# B_freq per site per MODE -- the discrimination the tract is defined on
f = (al.group_by("pos0", "mode")
       .agg((pl.col("carries") == "B").sum().alias("n_B"), pl.len().alias("n"),
            pl.col("A_allele").first(), pl.col("B_allele").first())
       .with_columns((pl.col("n_B") / pl.col("n")).alias("B_freq")))
w = (f.pivot(values="B_freq", index="pos0", on="mode", aggregate_function="first")
       .rename({"high": "B_freq_high", "low": "B_freq_low"})
       .join(f.select("pos0", "A_allele", "B_allele").unique(subset=["pos0"]), on="pos0", how="left")
       .with_columns((pl.col("B_freq_high") - pl.col("B_freq_low")).abs().alias("abs_delta")))

disc = w.filter(pl.col("abs_delta") >= DELTA)
inwin = disc.filter(pl.col("pos0").is_between(LO, HI))
print(f"mode-discriminating (|delta| >= {DELTA}): {disc.height} region-wide, {inwin.height} in {LO}-{HI}", flush=True)

ext = (pl.when(pl.col("B_freq_high") >= T_CORE).then(9)
         .when(pl.col("B_freq_high") >= T_12).then(12)
         .when(pl.col("B_freq_high") >= T_18).then(18)
         .otherwise(None))
out = (inwin.with_columns(ext.cast(pl.Int32).alias("tract_extent"))
            .sort("pos0")
            .select("pos0", pl.col("pos0").alias("pos_1based") + 1, "A_allele", "B_allele",
                    pl.col("B_freq_high").round(4), pl.col("B_freq_low").round(4),
                    pl.col("abs_delta").round(4), "tract_extent"))
out.write_csv(f"{R}/{STEM}.tract_sites.tsv", separator="\t")

n_tract = out.filter(pl.col("tract_extent").is_not_null()).height
print(f"\nnested tract sites: {n_tract}   (core {out.filter(pl.col('tract_extent')==9).height}, "
      f"+{out.filter(pl.col('tract_extent')==12).height} -> 12, "
      f"+{out.filter(pl.col('tract_extent')==18).height} -> 18)")
print(f"in-window but NOT in a nested extent: {out.filter(pl.col('tract_extent').is_null()).height}")
with pl.Config(tbl_rows=40, tbl_width_chars=150):
    print(out)
