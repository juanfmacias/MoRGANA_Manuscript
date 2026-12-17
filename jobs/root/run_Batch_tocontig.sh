#!/bin/bash
#SBATCH --job-name=goss_tocontig
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
set -euo pipefail

# One array task per (BED, AGP) pair. Manifest columns: BED, AGP, OUTPUT.
#   sbatch --array=1-36%12 run_Batch_tocontig.sh Parameters/tocontig_parameters.tsv
#
# NOTE on AGP choice: SMHT004 ships two scaffoldings. `GRCh38_scaffolded_DSA_*` is WRONG
# for these graphs -- only 20/23 scaffold lengths match the fasta MoRGANA aligned to,
# while `scaffolded_DSA_*` matches all 23 exactly (and is identical to the ragtag/ copy
# beside that fasta). The manifest uses `scaffolded_DSA_*` throughout.
read BED AGP OUT < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )

ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "=== $(basename $BED) (task $SLURM_ARRAY_TASK_ID) ==="
"$ENV/bin/gossamer" to-contig "$BED" --agp "$AGP" -o "$OUT"
