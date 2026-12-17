#!/bin/bash -l
#SBATCH --job-name=goss_pclaiprep
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
# Stage A of D_ST: join each haplotype's REFERENCE-track distortion to its LOCAL ancestry
# cluster (pCLAI column 10). One task per haplotype. Reference track, same as batch01.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
PKT=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
read ASM BED < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== $ASM (task $SLURM_ARRAY_TASK_ID) ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_prepare.py \
  "$PKT" "$ASM" "$BED" "$PKT/pclai"
