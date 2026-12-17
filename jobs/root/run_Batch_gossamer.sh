#!/bin/bash
#SBATCH --job-name=goss_donor
#SBATCH --mem=80G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
set -euo pipefail

# One array task per assembly. Manifest: one assembly name per line.
#   short read:  sbatch --array=1-12%6 run_Batch_gossamer.sh Parameters/donors_manifest.tsv
#   HiFi (10kb): sbatch --array=1-2 run_Batch_gossamer.sh Parameters/hifi_manifest.tsv \
#                       <hifi_root> 10000 <outdir>
# Extra args are optional and default to the short-read graph (1 kb bins).
read ASM < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )

ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "=== $ASM (task $SLURM_ARRAY_TASK_ID) ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/process_donor.py \
  "$ASM" ${2:+"$2"} ${3:+"$3"} ${4:+"$4"}
