#!/bin/bash -l
#SBATCH --job-name=goss_region
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_region_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_region_%A_%a.out
# Region subgraph extraction, one array task per haplotype (Juan, 2026-09-09: IQCK).
#   sbatch --array=1-N%16 region_subgraph.sbatch <manifest.tsv> <region chr:lo-hi> <tag>
# Manifest: col1 assembly, col2 graph root (the HPRC manifests). Writes
# analysis/region/<tag>/.parts/<assembly>.parquet; the roll-up concatenates them into ONE file
# and removes .parts (no per-haplotype intermediates left behind).
# WHAT COMES OUT per haplotype: every read edge whose source bin is syntenic to the region
# (both arms) and every donor2ref edge landing in it, each classified against the primary
# synteny mate +-1 bin -- the same expectation the leakage/contamination metrics use.
# 16G: the read partitions are ~350 MB compressed; the filters push down to a few hundred bins.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
MANIFEST="$1"; REGION="$2"; TAG="$3"
IFS=$'\t' read -r ASM ROOT _ < <( sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST" )
OUT=$D/analysis/region/$TAG/.parts; mkdir -p "$OUT"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  task ${SLURM_ARRAY_TASK_ID}  $(date)   $ASM  $REGION"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_subgraph_extract.py "$ROOT" "$ASM" "$OUT" --region "$REGION" --tol 1
