"""Audit n_donors in every cohort_recurrence on disk.

fata-engineer found hprc_r2_lattice reporting 161 donors for 98. That cohort mixes
_hap1/_hap2 and _mat/_pat naming and was run without a declaration. Checking whether any
OTHER cohort has the same defect rather than assuming their naming happens to work.
"""
import glob, os, re, polars as pl

for f in sorted(glob.glob("/scratch/twlab/Juan/GOSSAMER_Data/*/cohort_recurrence.parquet")):
    d = os.path.dirname(f)
    name = os.path.basename(d)
    co = pl.read_parquet(f, columns=["n_assemblies", "n_donors"])
    asms = [os.path.basename(p).replace(".motifs.parquet", "")
            for p in glob.glob(f"{d}/*.motifs.parquet")]
    truth = len({re.sub(r'_(hap\d+|mat|pat|h\d+|maternal|paternal)$', '', a, flags=re.I)
                 for a in asms})
    naive = len({re.sub(r'_hap\d+$', '', a) for a in asms})
    rep = co["n_donors"].max()
    flag = "  <== WRONG" if rep != truth else "  ok"
    print(f"{name:<26} assemblies {len(asms):>4}  n_donors reported {rep:>4}  "
          f"true {truth:>4}  name-strip would give {naive:>4}{flag}")
