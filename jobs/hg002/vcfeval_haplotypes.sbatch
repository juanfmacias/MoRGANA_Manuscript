#!/bin/bash -l
#SBATCH --job-name=goss_vcfehap
#SBATCH --mem=24G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfehap_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfehap_%j.out
# Per-haplotype view of the HG002 vcfeval TP/FP/FN vs distortion (mat / pat motifs, joint class, phase-aware
# carrier view on the truth records). Runs on the outputs of vcfeval_bins.sbatch + vcfeval_variants.sbatch.
# Juan, 2026-09-12 ("yes do the per-haplotype view").
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/hg002_vcfeval_haplotypes.py"
ls -la /scratch/twlab/Juan/GOSSAMER_Data/hg002/vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar/analysis | grep hap
