#!/bin/bash -l
#SBATCH --job-name=goss_sweep_s2
#SBATCH --mem=160G
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s2_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s2_%A_%a.out
# Bin-size sweep, standard packet STAGE 2 (enrichment + per-element), one task per ARM.
# Reference track only. enrich_features recomputes every annotation overlap AT THIS ARM'S BIN SIZE from the source
# GTF/BEDs, so the prebuilt refs/GRCh38_bin_annotations.1kb.parquet is NOT used here and no 1 kb assumption leaks in.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
OUT=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep
read ARM BIN GRAPH < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== HG002_mat  arm $ARM  bin $BIN  stage 2 ==="; hostname; date
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/features_all_donors.py HG002_mat "$OUT/$ARM" "$BIN"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/per_element_all_donors.py HG002_mat "$OUT/$ARM" "$BIN"
