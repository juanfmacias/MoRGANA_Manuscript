#!/bin/bash -l
#SBATCH --job-name=goss_clinother
#SBATCH --mem=6G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinother_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinother_%j.out
# Attribute the ClinVar "Other" class's 9-14x excess in presence-significant bins to loci (follow-up to
# clinvar_intersect.sbatch, job 46927971). Reads the per-record table (88 MB) only. Juan, 2026-09-11.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
A=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/clinvar_other_class.py" "$A/clinvar.20260905.dst.parquet" "$A" --q 0.05
