"""Pin the definitional fraction of `attraction` by joining the status flag that
motifs.parquet drops back from annotations.parquet on node_id.

motifs.parquet reports status='ok' for every reference bin; annotations.parquet
carries status='no_synteny_source'. So the documented "status-filter first" rule
is unexecutable against motifs.parquet. Recover the flag and measure how much of
`attraction` is definitional, per run, across the read-length sweep.
"""
import polars as pl

ROOT = "/scratch/twlab/Juan/GOSSAMER_Data"
RUNS = [("hg002_sr50", "2x50"), ("hg002_sr75", "2x75"),
        ("hg002_sr100", "2x100"), ("hg002", "2x150")]

rows = []
for d, lab in RUNS:
    for hap in ("mat", "pat"):
        flagged = (pl.scan_parquet(f"{ROOT}/{d}/HG002_{hap}.annotations.parquet")
                     .filter((pl.col("coordinate_system") == "reference")
                             & (pl.col("status") == "no_synteny_source"))
                     .select("node_id").unique().collect())
        mot = (pl.scan_parquet(f"{ROOT}/{d}/HG002_{hap}.motifs.parquet")
                 .filter(pl.col("coordinate_system") == "reference")
                 .select(["node_id", "motif", "import_interchrom"]).collect())
        j = mot.join(flagged.with_columns(defl=pl.lit(True)), on="node_id", how="left") \
               .with_columns(pl.col("defl").fill_null(False))
        att = j.filter(pl.col("motif") == "attraction")
        n_att = att.height
        n_defl = att.filter(pl.col("defl")).height
        n_imp = att.filter(pl.col("import_interchrom") >= 0.5).height
        # bins that are ONLY definitional: flagged and without strong interchrom import
        n_only = att.filter(pl.col("defl") & (pl.col("import_interchrom") < 0.5)).height
        nonsimple = j.filter(pl.col("motif") != "simple").height
        nonsimple_ok = j.filter((pl.col("motif") != "simple") & ~pl.col("defl")).height
        rec = dict(run=lab, hap=hap,
                   ref_bins=j.height,
                   flagged_bins=j.filter(pl.col("defl")).height,
                   n_attraction=n_att,
                   defl=n_defl, pct_defl=round(100 * n_defl / n_att, 1),
                   defl_only=n_only, pct_defl_only=round(100 * n_only / n_att, 1),
                   import_ge05=n_imp,
                   pct_dist_all=round(100 * nonsimple / j.height, 2),
                   pct_dist_flagfilt=round(
                       100 * nonsimple_ok / j.filter(~pl.col("defl")).height, 2))
        rows.append(rec)
        print(rec, flush=True)

df = pl.DataFrame(rows)
print()
print(df)
print()
print("### pooled over haps: pct distorted, unfiltered vs no_synteny_source-removed ###")
print(df.group_by("run").agg(
    ((pl.col("pct_dist_all") * pl.col("ref_bins")).sum() / pl.col("ref_bins").sum())
        .round(2).alias("pct_dist_all"),
    ((pl.col("pct_dist_flagfilt") * (pl.col("ref_bins") - pl.col("flagged_bins"))).sum()
        / (pl.col("ref_bins") - pl.col("flagged_bins")).sum())
        .round(2).alias("pct_dist_flagfilt"),
    pl.col("flagged_bins").sum(),
).sort("run"))
df.write_csv(f"{ROOT}/hg002/sweep_attraction_definitional.tsv", separator="\t")
print("\nwrote", f"{ROOT}/hg002/sweep_attraction_definitional.tsv")
