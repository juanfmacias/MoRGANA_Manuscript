#!/bin/bash
#SBATCH --job-name=goss_stitch
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:40:00
set -euo pipefail
read ASM < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/stitch_donor.py "$ASM"
