#!/bin/bash -l
#SBATCH --job-name=goss_paralogroll
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_paralogroll_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_paralogroll_%j.out
# Roll up the per-haplotype synteny parts of region_paralogy.sbatch (scripts/region_paralogy_rollup.py) into
# <tag>.paralogy.{parquet,haplotypes.tsv,by_cluster.tsv}; the script removes .paralogy_parts on success.
# IQCK ran this as a bare command (job 46772035, 2026-09-09); this is that command, recorded.
#   Usage: sbatch [--dependency=afterok:<arrays>] region_paralogy_rollup.sbatch <tag> [--leak-col frac_same_chrom_off]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
TAG="$1"; shift; R=$D/analysis/region/$TAG
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $TAG  $*"
echo "parts present: $(ls "$R"/.paralogy_parts/*.parquet | wc -l)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_paralogy_rollup.py "$R/.paralogy_parts" "$R" "$TAG" "$@"
ls -la --time-style=long-iso "$R" | awk '/paralogy/ {print $5, $7, $8}'
