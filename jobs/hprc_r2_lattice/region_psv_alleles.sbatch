#!/bin/bash -l
#SBATCH --job-name=goss_psvhap
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvhap_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvhap_%A_%a.out
# Per-haplotype alleles at the PSV positions, from MoRGANA's assembly-to-GRCh38 PAF (long cs).
#   sbatch --array=1-N%32 region_psv_alleles.sbatch <manifest.tsv> <chrom> <win_lo> <win_hi> <psv.tsv> <parts_dir>
# The PAF lives beside the graph root: <root>/../../../paf/<assembly>.hg38.primary25.asm10.paf
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
MANIFEST="$1"; CHR="$2"; LO="$3"; HI="$4"; PSV="$5"; PARTS="$6"; mkdir -p "$PARTS"
IFS=$'\t' read -r ASM ROOT _ < <( sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST" )
BATCH=$(dirname "$(dirname "$(dirname "$ROOT")")")          # .../batchNN/<asm>/combined/graph -> .../batchNN
PAF="$BATCH/paf/$ASM.hg38.primary25.asm10.paf"
[ -s "$PAF" ] || { echo "MISSING PAF: $PAF"; exit 1; }
echo "host $(hostname)  task ${SLURM_ARRAY_TASK_ID}  $ASM  $PAF"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_psv_alleles.py "$PAF" "$ASM" "$CHR" "$LO" "$HI" "$PSV" "$PARTS/$ASM.tsv"
