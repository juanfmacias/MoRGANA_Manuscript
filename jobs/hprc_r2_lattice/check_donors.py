"""Does cohort_recurrence report the right donor count?

fata-engineer, 2026-08-29: n_donors reports 161 for a 98-donor cohort, because donors were
derived from assembly names and _mat/_pat did not collapse (35 + 126 = 161).

HPRC r2 uses BOTH naming conventions -- <donor>_hap1/_hap2 and <donor>_mat/_pat. If the
derivation only strips _hap[12], every mat/pat haplotype becomes its own "donor" and
n_donors, n_donors_distorted and donor_recurrence are all wrong.
"""
import polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
co = pl.read_parquet(f"{D}/cohort_recurrence.parquet", columns=["n_assemblies", "n_donors"])
print(f"cohort rows {co.height:,}")
print(f"n_assemblies max {co['n_assemblies'].max()}   n_donors max {co['n_donors'].max()}")
print(f"n_donors distinct: {sorted(co['n_donors'].unique().to_list())[-6:]}")

man = [l.split('\t')[0] for l in open(f"{D}/Parameters/hprc_r2_manifest.tsv") if l.strip()]
import re
hap_only = {re.sub(r'_(hap1|hap2)$', '', a) for a in man}
both = {re.sub(r'_(hap1|hap2|mat|pat)$', '', a) for a in man}
print(f"\nassemblies {len(man)}")
print(f"donors if only _hap[12] collapses : {len(hap_only)}   <- the buggy count")
print(f"donors if _mat/_pat also collapses: {len(both)}   <- the truth")
n_mp = sum(1 for a in man if a.endswith(('_mat', '_pat')))
print(f"assemblies named _mat/_pat: {n_mp}   _hap1/_hap2: {len(man)-n_mp}")
