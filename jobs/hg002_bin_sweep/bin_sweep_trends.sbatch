#!/bin/bash -l
#SBATCH --job-name=goss_sweep_tr
#SBATCH --mem=120G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_tr_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_tr_%j.out
# Trends across the sweep arms (scripts/bin_sweep_trends.py). Juan, 2026-09-17: read what 1000/500/250 already say
# before committing a 700 GB reservation to the 75 bp arm.
# 120G: the arms are read one at a time and the largest motif table is bin250's ~36M rows; the quantile and
# concentration passes sort one metric's column at a time.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/bin_sweep_trends.py \
  /scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep bin1000:1000 bin500:500 bin250:250
