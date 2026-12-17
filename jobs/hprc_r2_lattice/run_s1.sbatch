#!/bin/bash -l
#SBATCH --job-name=goss_hprc_s1
#SBATCH --mem=110G
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
# HPRC r2 lattice, batches 01-04, standard packet STAGE 1 (metrics + motifs).
# bin_size 1000 is the bin the graphs were built at -- verified by gate 46136072, not
# assumed. Passing anything else silently rescales every absolute metric.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
OUT=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
read ASM GRAPH BATCH < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== $ASM ($BATCH, task $SLURM_ARRAY_TASK_ID) — HPRC r2 lattice, 1 kb bins ==="
hostname
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/process_donor.py \
  "$ASM" "$GRAPH" 1000 "$OUT"
