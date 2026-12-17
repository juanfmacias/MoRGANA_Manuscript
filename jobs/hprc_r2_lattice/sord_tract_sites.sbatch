#!/bin/bash -l
#SBATCH --job-name=goss_tract
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tract_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tract_%j.out
# The 18 SORD tract sites for Figure 8 panel G, with the mode-based rule that defines them (FATA's request,
# 2026-09-22). 8G/15m: psv_alleles.tsv is 21 MB / 287k rows, a group_by and a pivot.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/sord_tract_sites.py \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/region/SORD_chr15_45023000_45078000 "$@"
