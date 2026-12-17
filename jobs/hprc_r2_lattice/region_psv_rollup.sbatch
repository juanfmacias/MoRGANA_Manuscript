#!/bin/bash -l
#SBATCH --job-name=goss_psvroll
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvroll_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvroll_%j.out
# Roll up the per-haplotype PSV-allele parts of region_psv_alleles.sbatch (scripts/region_psv_rollup.py) into
# <tag>.psv_alleles.tsv, .psv_by_cluster.tsv, .snv_by_cluster.tsv, .haplotype_psv.tsv; the parts dir is removed on success.
# IQCK ran this as a bare command (job 46816529, 2026-09-09); this is that command, recorded.
#   Usage: sbatch [--dependency=afterok:<arrays>] region_psv_rollup.sbatch <tag> <psv table name, in the region dir> \
#          [--leak-col frac_same_chrom_off] [--mode-threshold 0.065]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
TAG="$1"; PSV="$2"; shift 2; R=$D/analysis/region/$TAG
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $TAG  $PSV  $*"
echo "parts present: $(ls "$R"/.psv_parts/*.tsv | wc -l)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_psv_rollup.py "$R/.psv_parts" "$R/$PSV" "$R/$TAG.haplotypes.tsv" "$R/$TAG" "$@"
rm -rf "$R/.psv_parts"
echo "removed $R/.psv_parts"
ls -la --time-style=long-iso "$R" | awk '/psv/ {print $5, $7, $8}'
