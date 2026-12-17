#!/bin/bash
#SBATCH --job-name=goss_geneimp
#SBATCH --mem=110G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:50:00
#SBATCH --output=/scratch/twlab/Juan/GOSSAMER_Data/Logs/geneimp_%A_%a.out
set -euo pipefail
MANIFEST=/scratch/twlab/Juan/GOSSAMER_Data/Parameters/gene_improvement_manifest.txt
read ASM < <( sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST" )
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/gene_improvement.py "$ASM"
