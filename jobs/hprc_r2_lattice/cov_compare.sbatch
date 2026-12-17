#!/bin/bash -l
#SBATCH --job-name=goss_covcmp
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_covcmp_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_covcmp_%j.out
#
# COMPARE-BEFORE-REPLACE on the two-sided coverage-imbalance re-run (job 46605544).
# Predicts which columns must move and which must not, and fails if either is violated.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): both parquets are the
# per-GRCh38-interval variance partition of ref_align_coverage_imbalance across 194 haplotypes
# grouped by local ancestry, autosomes only. Same 194 prep files, same guards, same intervals
# -- the ONLY difference is the indicator, |y| >= 0.5 versus y >= 0.5. So dst_value (which
# partitions the raw log-ratio) must be bit-identical and only the indicator-derived columns
# may move. Expect ~2,736,173 scored dst_value in both.
#
# 48G: two ~140 MB parquets joined on three keys.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
A=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_cov_compare.py \
  "$A/cohort.dst_ref_align_coverage_imbalance.parquet" \
  "$A/cohort.dst_ref_align_coverage_imbalance.parquet.onesided_bak"
