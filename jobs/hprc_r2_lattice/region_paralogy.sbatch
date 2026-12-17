#!/bin/bash -l
#SBATCH --job-name=goss_paralog
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:10:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_paralog_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_paralog_%A_%a.out
# Synteny (assembly-to-GRCh38) view of a locus and its paralog, one array task per haplotype.
#   sbatch --array=1-N%16 region_paralogy.sbatch <manifest.tsv> <regionA> <regionB> <tag>
# Writes analysis/region/<tag>/.paralogy_parts/<assembly>.parquet; a roll-up concatenates and removes.
# WHAT COMES OUT: every synteny edge (primary + secondary, aligned_bp) of the donor bins whose
# primary mate is in A, and of those whose primary mate is in B -- i.e. what each assembly's copy of
# the locus aligns to in GRCh38 and how well, and whether any copy has flipped to the paralog.
# 8G: the synteny partition is ~35 MB.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
MANIFEST="$1"; A="$2"; B="$3"; TAG="$4"
IFS=$'\t' read -r ASM ROOT _ < <( sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST" )
OUT=$D/analysis/region/$TAG/.paralogy_parts; mkdir -p "$OUT"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  task ${SLURM_ARRAY_TASK_ID}  $(date)   $ASM"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_paralogy_extract.py "$ROOT" "$ASM" "$OUT" --region "$A" --paralog "$B"
