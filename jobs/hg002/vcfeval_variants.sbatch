#!/bin/bash -l
#SBATCH --job-name=goss_vcfevar
#SBATCH --array=0-3
#SBATCH --mem=20G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfevar_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfevar_%A_%a.out
# Per-record distortion + GIAB strata for the four rtg vcfeval classes of the HG002 HiSeqX DV1.0 vs GIAB
# v5.0q smvar run (job 47034112): the same treatment hg002_variants.py / hg002_variant_strata.py gave the
# truth set. One array task per class. Juan, 2026-09-12 ("yes do the per-bin join").
# 20G: measured 14.4 GB peak on the 4.4M-record classes (tp, tp-baseline), 6.9 GB on fp / fn (2026-09-12).
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
CLASSES=(tp fp fn tp-baseline)
CLS=${CLASSES[$SLURM_ARRAY_TASK_ID]}
echo "host $(hostname)  job ${SLURM_JOB_ID:-none} task ${SLURM_ARRAY_TASK_ID:-none} class $CLS  $(date)"
"$ENV/bin/python" -u "$S/hg002_vcfeval_variants.py" "$CLS"
