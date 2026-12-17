#!/bin/bash -l
#SBATCH --job-name=goss_mapqbin
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:10:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_mapqbin_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_mapqbin_%j.out
# MAPQ composition of the mass leaving each SOURCE bin for the main paralog, per pCLAI cluster
# (scripts/region_mapq_by_bin.py; the destination is given by coordinates, so it serves a same-chromosome paralog too).
# IQCK ran it as a bare command (job 46772621, 2026-09-09); this is that command, recorded.
#   Usage: sbatch region_mapq_by_bin.sbatch <tag> <dest_chrom> <dest_lo> <dest_hi>   -> analysis/region/<tag>/<tag>.mapq_by_bin.tsv
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
TAG="$1"; DC="$2"; DLO="$3"; DHI="$4"; R=$D/analysis/region/$TAG
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $TAG  dest $DC:$DLO-$DHI"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_mapq_by_bin.py "$R/$TAG.edges.parquet" "$R/$TAG.haplotypes.tsv" "$DC" "$DLO" "$DHI" "$R/$TAG.mapq_by_bin.tsv"
