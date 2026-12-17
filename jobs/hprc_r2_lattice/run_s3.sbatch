#!/bin/bash -l
#SBATCH --job-name=goss_hprc_s3
#SBATCH --mem=200G
# SIZING HISTORY, all measured:
#   96G   OOM'd at 97.5 GB on the first 196-table attempt (46142583).
#   400G  single-pass 196 tables, peaked 358 GB (46180156) -- the ~260 GB prediction from
#         the 22-table SMaHT cohort (29 GB x 8.9) was low.
#   464 tables single-pass would project to ~850 GB; largest node is 750 GB. So gossamer
#         cohort now rolls up PER CONTIG (GOSSAMER db85fbc, default; exact by construction,
#         validated .equals() vs the canonical 196 table in job 46708378): 196 tables
#         peaked 52.7 GB, wall 14:44. 464 tables projects to ~125 GB, ~35 min.
#   200G  = 1.6x that projection, inside the 245 GB general class. 2026-09-08.
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=Logs/s3-%j.out
#SBATCH --error=Logs/s3-%j.err
# HPRC r2 lattice, standard packet STAGE 3 (cohort recurrence).
#
# ONE roll-up over ALL haplotypes present -- Juan's ruling 2026-08-29, and again 2026-09-08
# ("all the batches are now complete"): 464 haplotypes / 232 donors, batches 01-10. The
# glob below picks up every motif table in the directory, so this must run AFTER stage 1
# has finished for every batch (chained afterok on stage 2). batch01 + the first 16 of
# batch02 predate MoRGANA's short-read strand fix (8fe51e7); everything else postdates it
# -- 100 pre / 364 post. Recorded rather than silently pooled: the split is a component
# of conditioning `a`, and the measured effect on short read was 0.28 points.
# Overwrites cohort_recurrence.* in place: one canonical version (Juan, 2026-09-06). The
# 196-haplotype numbers stay on the record in HPRC_r2_lattice_batches01-04.md.
#
# NOTHING excluded. This cohort INCLUDES chrM as a source on both haplotypes by design
# (NuMT capture, Juan 2026-08-06) -- the opposite of the SMaHT scaffold cohort. chrX/chrY
# are kept: HPRC r2 is a mixed-sex cohort where excluding chrX would discard real
# within-donor data (docs/COHORT.md section 4).
# DECLARATION ADDED 2026-08-29. Without it, donor is derived by stripping _hap\d+$,
# which leaves this cohort's 126 _mat/_pat assemblies each as their own donor:
# n_donors came out 161 against a true 98 (35 collapsed + 126 not). Raised by
# fata-engineer and confirmed. Every donor-level column was affected -- n_donors,
# n_donors_distorted, donor_recurrence, n_donors_both_haps, n_donors_hap_discordant.
# The recurrence CLASSES use assembly counts and were unaffected.
# The pre-declaration copy (cohort_recurrence.noDeclaration.*) was deleted 2026-09-08 on Juan's
# instruction -- one canonical cohort_recurrence.* only.
# NO DECLARATION -- reverted 2026-09-01 on Juan's instruction.
#
# I added one to make n_donors read 98 instead of 161. That was misconceived. In GOSSAMER's
# core vocabulary DONOR MEANS THE SOURCE ASSEMBLY, i.e. the donor HAPLOTYPE: motif.py aliases
# `assembly` to `donor_id`, and schema.py states the donor layer is keyed by
# (assembly, DonorChrom, DonorStart) with hap1 and hap2 explicitly distinct. Juan, 2026-09-01:
# "it's a donor haplotypes man". Under that meaning n_donors should equal n_assemblies (196);
# 161 and 98 are both wrong, and 98 is wrong in a more confident way.
#
# cohort.py is the only place that redefines donor as the INDIVIDUAL (stripping _hapN). That
# is a terminology collision in the tool, not a data defect. Nothing consumes those columns:
# every analysis column -- recurrence_class, breadth, class_concordance, dominant_motif,
# n_distorted, all per-motif counts -- was byte-identical across all 2,938,044 loci with and
# without the declaration. Recurrence is computed over ASSEMBLIES, and the transport graphs
# are per-haplotype and never mingle within a donor.
#
# COMPARE-BEFORE-REPLACE, added 2026-09-13 with the re-run for Juan's `distorted_families` = all-non-simple ruling.
# This step overwrites a canonical table in place, so on a RE-RUN (a table already on disk) it now writes to a
# hidden staging path first and scripts/cohort_compare_replace.py refuses the replacement unless every
# INPUT-DESCRIBING column -- loci, n_assemblies, n_donors, every per-motif count, the donor-pair columns -- is
# identical to what is there, and unless n_distorted == n_assemblies - n_simple on the new table. A changed input
# (a missing haplotype, a re-run stage 1) therefore cannot be mistaken for an intended definition change; the
# derived layer (n_distorted, breadth, class_concordance, dominant_*, recurrence_class) is free to move and the
# before/after is printed. Same shape as validate_s3_chunked.sbatch (job 46708378), which wrote to a hidden dir and
# kept the result only on a pass. FIRST run of a packet (no table yet) is unchanged: straight to the final path.
# Prior art re-checked 2026-09-13: no `gossamer cohort` entry in JuanMacias_ELN, no run_Batch_* wrapper for a
# cohort roll-up or a compare-then-replace in JuanMacias_General_Code.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "gossamer: $(cd /scratch/twlab/Juan/GOSSAMER && git log --oneline -1)"
echo "motif tables: $(ls $D/*.motifs.parquet | wc -l)"
if [ -f "$D/cohort_recurrence.parquet" ]; then
    S=$D/.staging_s3; mkdir -p "$S"
    # RESUMABLE: a staged roll-up from a previous attempt is reused rather than recomputed. The roll-up is a
    # ~65-minute, 115 GB job and the comparison that follows it is seconds, so a failure in the comparison (as in
    # 47190960, a bug in my own diff-reporting path) must not cost the roll-up again. Delete .staging_s3 to force
    # a fresh roll-up.
    if [ -f "$S/cohort_recurrence.parquet" ]; then
        echo "REUSING the staged roll-up in $S (delete it to force a recompute):"
        ls -la "$S" | awk 'NR>1{print $5, $9}'
    else
        "$ENV/bin/gossamer" cohort $D/*.motifs.parquet -o "$S/cohort_recurrence.parquet"
    fi
    echo; echo "=== compare-before-replace (a table was already on disk) ==="
    "$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/cohort_compare_replace.py \
        "$D/cohort_recurrence.parquet" "$S/cohort_recurrence.parquet" --replace
    rmdir "$S" 2>/dev/null || { echo "staging kept:"; ls -la "$S"; }
else
    "$ENV/bin/gossamer" cohort $D/*.motifs.parquet -o $D/cohort_recurrence.parquet
fi
ls -la $D/cohort_recurrence.* | awk '{print $5, $9}'
