#!/bin/bash -l
#SBATCH --job-name=goss_vcfebins
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:40:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfebins_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfebins_%j.out
# Per-1kb-bin TP/FP/FN of the HG002 short-read callset (rtg vcfeval vs GIAB v5.0q) joined to HG002's
# diploid distortion and the GRCh38 bin annotations, plus the class-level rate tables. Submit with
# --dependency=afterok:<vcfeval_variants array>. Juan, 2026-09-12.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/hg002_vcfeval_bins.py"
ls -la /scratch/twlab/Juan/GOSSAMER_Data/hg002/vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar/analysis | awk 'NR>1{print $5, $9}'
