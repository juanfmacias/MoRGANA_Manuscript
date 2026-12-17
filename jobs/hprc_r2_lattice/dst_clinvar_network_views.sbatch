#!/bin/bash -l
#SBATCH --job-name=goss_clinviews
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinviews_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinviews_%j.out
# The ClinVar -> gene/cCRE -> OMIM network read both ways (recurrence >= 24 haplotypes; D_ST q < 0.05) and
# their intersection, as compact tables under analysis/clinvar/network/views/. Juan, 2026-09-12.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/dst_clinvar_network_views.py" --min-hap 24 --q 0.05
find /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network/views -type f | xargs ls -la | awk '{print $5, $9}'
