#!/bin/bash -l
#SBATCH --job-name=goss_pcver
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_pcver_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_pcver_%j.out
#
# COMPARE-BEFORE-REPLACE for the stage-A re-run that added pc1/pc2/w_start/w_end
# (array 46614926). The old files are in pclai.pre_pc/ until this passes.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05):
#   pclai.pre_pc/*.pclai_metrics.parquet = the 194 stage-A files everything today ran on:
#   per GRCh38 1 kb bin per haplotype, distortion metrics + pCLAI centroid label + score +
#   is_definitional. 2,918,737 bins/hap incl. chrX/chrY (no ancestry calls there).
#   pclai/*.pclai_metrics.parquet = the same, minus chrX/chrY (explicit drop, Juan 2026-09-05),
#   plus the haplotype's own PC position from BED column 4 and its window bounds. Every old
#   column must be bit-identical on the autosomes; PC present exactly where cluster is.
#
# 48G: two ~40 MB parquets per haplotype, 194 pairs, sequential.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_pc_verify.py \
  "$D/pclai.pre_pc" "$D/pclai"
