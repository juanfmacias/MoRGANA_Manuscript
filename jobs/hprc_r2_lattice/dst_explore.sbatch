#!/bin/bash -l
#SBATCH --job-name=goss_dstexp
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstexp_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstexp_%j.out
#
# EXPLORATION extract for D_ST. No threshold, no null -- Juan 2026-09-05: "the permutation
# null is a decision, to make an informed decision we first need to sanity check/explore the
# results."
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard; re-read 2026-09-05, again 2026-09-08):
#   each cohort.dst_<metric>.parquet = for every GRCh38 1 kb AUTOSOMAL reference interval, the
#   variance-partition coefficient of that distortion metric across the cohort's haplotypes,
#   grouped by LOCAL ancestry at that interval, plus n_hap / n_clusters and the invariance
#   class naming which kind of undefined an unscored interval is.
#   2026-09-05 run: 194 haplotypes / 97 donors (the "192" first written here was the stale
#     pre-HG002 count). prep = 2,918,737 bins/hap incl. chrX/chrY, 2,710,638 ancestry-called;
#     tables 2,740,609-2,740,617 intervals.
#   2026-09-08 run (job 46708726, chained after dst 46708703/06/09/12/15): 456 haplotypes /
#     228 donors = 464 - 2 with no pCLAI - 6 held out on an assembly-version question.
#     prep = 2,765,093 bins/hap (chrX/chrY now dropped in stage A), ancestry-called count
#     unchanged per haplotype. Interval count should stay ~2.74M: it is a union over
#     haplotypes and the 194 already covered it. n_hap must now reach 456.
#
# 16G, from 46600156: MaxRSS 3.4 GB at 194 haplotypes. These tables are per-interval, not
# per-(haplotype, interval), so their size does not scale with cohort; 16G still holds.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
OUT="$D/analysis/explore"

echo "=== D_ST EXPLORATION EXTRACT ==="
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo

"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/dst_explore_extract.py \
  "$D/analysis" "$OUT" --sub 150000 --seed 12345

echo
echo "=== files written ==="
ls -la "$OUT"
du -sh "$OUT"
