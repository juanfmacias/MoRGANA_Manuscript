#!/bin/bash -l
#SBATCH --job-name=goss_omimcases
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_omimcases_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_omimcases_%j.out
# The ancestry-differentiated OMIM cases of the ClinVar network (D_ST view), one row per OMIM morbid gene
# with variant tiers, differentiation, recurrence, cluster pattern and phenotype. Juan, 2026-09-12.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/dst_clinvar_omim_cases.py" "${1:-both}"
ls -la /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network/views/${1:-both}/ | awk 'NR>1{print $5, $9}'
