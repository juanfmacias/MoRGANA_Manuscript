#!/bin/bash
#SBATCH --job-name=goss_features
#SBATCH --mem=12G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
set -euo pipefail
read ASM < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "=== $ASM (task $SLURM_ARRAY_TASK_ID) ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/features_all_donors.py "$ASM"
