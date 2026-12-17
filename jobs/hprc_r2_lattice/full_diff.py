"""Did adding the declaration change ANYTHING beyond the donor columns?

Juan, 2026-09-01: "did you just fuck something up by imposing this?" Checking every column,
not just recurrence_class. The declaration also supplies `hap` -- before, the regex
extracted `_hap(\d+)` so mat/pat got a NULL haplotype and were excluded from the allelic
comparison. That is the one place a change could propagate beyond bookkeeping.
"""
import polars as pl
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
old = pl.read_parquet(f"{D}/cohort_recurrence.noDeclaration.parquet")
new = pl.read_parquet(f"{D}/cohort_recurrence.parquet")
print(f"rows  old {old.height:,}   new {new.height:,}")
print(f"cols  old {len(old.columns)}   new {len(new.columns)}")
if set(old.columns) != set(new.columns):
    print("  col diff:", set(old.columns) ^ set(new.columns))
j = old.join(new, on="node_id", how="inner", suffix="_n")
print(f"joined {j.height:,}\n")
print(f"{'column':<28} {'differing rows':>16} {'verdict'}")
print("-" * 62)
for c in old.columns:
    if c == "node_id" or f"{c}_n" not in j.columns:
        continue
    a, b = pl.col(c), pl.col(f"{c}_n")
    d = j.filter((a != b) | (a.is_null() & b.is_not_null()) | (a.is_not_null() & b.is_null()))
    tag = "IDENTICAL" if d.height == 0 else ("donor bookkeeping" if "donor" in c else "*** CHANGED ***")
    print(f"{c:<28} {d.height:>16,}  {tag}")
