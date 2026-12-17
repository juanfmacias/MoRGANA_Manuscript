"""Did the declaration actually fix the donor grouping? Compare against the preserved
pre-declaration output rather than trusting the run completed."""
import polars as pl
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
C = ["n_assemblies", "n_donors", "n_donors_distorted", "n_donors_both_haps",
     "n_donors_hap_discordant"]
old = pl.read_parquet(f"{D}/cohort_recurrence.noDeclaration.parquet")
new = pl.read_parquet(f"{D}/cohort_recurrence.parquet")
print(f"{'column':<28} {'before (max)':>14} {'after (max)':>14}")
print("-" * 58)
for c in C:
    if c in old.columns and c in new.columns:
        print(f"{c:<28} {old[c].max():>14} {new[c].max():>14}")
print(f"\nrows  before {old.height:,}   after {new.height:,}")
j = old.select(["node_id", "recurrence_class"]).join(
    new.select(["node_id", "recurrence_class"]), on="node_id", how="inner", suffix="_new")
ch = j.filter(pl.col("recurrence_class") != pl.col("recurrence_class_new"))
print(f"recurrence_class changed on {ch.height:,} / {j.height:,} loci "
      f"({100*ch.height/j.height:.3f}%)")
