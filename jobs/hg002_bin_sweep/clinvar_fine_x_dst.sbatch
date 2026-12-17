#!/bin/bash -l
#SBATCH --job-name=goss_cvdst
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cvdst_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cvdst_%j.out
# P/LP that are both close to distortion at 250 bp (HG002_mat) and ancestry-differentiated at 1 kb (456-haplotype
# cohort). Juan, 2026-09-18: "I was hoping for one that is also population differentiated".
# A hybrid of two grids by necessity: D_ST needs the cohort and the cohort is at 1 kb, so the fine grid can say
# the variant is near the distortion but only the kilobase can say the locus differentiates.
# 48G: 2,860 records joined to the cohort's 2.9M-bin D_ST, null and recurrence tables.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/clinvar_fine_x_dst.py \
  "$D/analysis/clinvar_at_bin.plp.tsv" \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice \
  "$D/analysis"
