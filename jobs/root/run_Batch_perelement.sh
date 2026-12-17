#!/bin/bash
#SBATCH --job-name=goss_perelem
#SBATCH --mem=26G
#SBATCH --cpus-per-task=4
#SBATCH --time=03:00:00
set -euo pipefail
read ASM < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "=== $ASM (task $SLURM_ARRAY_TASK_ID) ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/per_element_all_donors.py "$ASM"
