"""How much of `attraction` is real cross-chromosomal transport, and how much is
"this bin has no donor counterpart, so contamination is 1.0 by construction"?

The rule ORs two unrelated conditions:
    contamination >= 0.3 AND ( import_interchrom >= 0.5  OR  n_expected_sources == 0 )
                              \_ case A: measured _/     \_ case B: definitional _/

Case B is the reference-side mirror of orphan_leak -- a statement about sequence content
(GRCh38 holds what the donor lacks), not about where reads went. It is also what made
every chrX bin `attraction` in the hap1 assemblies.

`no_synteny_source` on ref_align_coverage_imbalance marks expected==0 exactly, so it
identifies case B without recomputing topology.
"""
import polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/all_donors"
ASM = "SMHT001_hap1"

mot = (pl.scan_parquet(f"{D}/{ASM}.motifs.parquet")
         .filter((pl.col("coordinate_system") == "reference"))
         .select("node_id", "contig", "motif", "contamination", "import_interchrom")
         .collect())

nosrc = (pl.scan_parquet(f"{D}/{ASM}.annotations.parquet")
           .filter((pl.col("metric_name") == "ref_align_coverage_imbalance"))
           .select("node_id", pl.col("status").alias("cov_status"))
           .collect())

m = mot.join(nosrc, on="node_id", how="left")
att = m.filter(pl.col("motif") == "attraction")
print(f"{ASM}: {att.height:,} attraction bins\n")

caseB = pl.col("cov_status") == "no_synteny_source"
caseA = pl.col("import_interchrom") >= 0.5

split = att.with_columns(
    pl.when(caseB & ~caseA).then(pl.lit("B only — no expected source (definitional)"))
      .when(caseA & ~caseB).then(pl.lit("A only — foreign inflow >= 0.5 (measured)"))
      .when(caseA & caseB).then(pl.lit("both"))
      .otherwise(pl.lit("neither?! — check the rule")).alias("case"))

print(split.group_by("case").agg(pl.len().alias("n"))
           .with_columns((pl.col("n") * 100 / att.height).round(2).alias("pct"))
           .sort("n", descending=True))

print("\n=== case B by contig (the chrX/chrY signature) ===")
print(split.filter(caseB).group_by("contig").agg(pl.len().alias("n"))
           .sort("n", descending=True).head(8))

print("\n=== contamination distribution, by case ===")
print(split.group_by("case").agg(
    pl.col("contamination").mean().round(4).alias("mean"),
    pl.col("contamination").median().round(4).alias("median"),
    (pl.col("contamination") >= 0.999).mean().round(4).alias("frac_exactly_1")))
