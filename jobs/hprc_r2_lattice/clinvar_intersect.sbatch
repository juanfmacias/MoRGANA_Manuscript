#!/bin/bash -l
#SBATCH --job-name=goss_clinvar
#SBATCH --mem=24G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:40:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinvar_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinvar_%j.out
# ClinVar (GRCh38 release in refs/clinvar/clinvar.vcf.gz) x cohort D_ST tables (Juan, 2026-09-10).
# 24G: ~3.5M ClinVar records parsed in Python, then joins to the five ~2.7M-row D_ST tables one at a time.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
VCF=/scratch/twlab/Juan/GOSSAMER_Data/refs/clinvar/clinvar.vcf.gz
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/clinvar_intersect.py" "$VCF" "$D/analysis" "$D/analysis/clinvar" --q 0.05
ls -la "$D/analysis/clinvar" | tail -n +2 | awk '{print $5, $9}'
