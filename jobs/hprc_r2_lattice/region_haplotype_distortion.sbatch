#!/bin/bash -l
#SBATCH --job-name=goss_regiondist
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_regiondist_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_regiondist_%j.out
# Which haplotypes are distorted inside a GRCh38 region, from the D_ST prep files (scripts/region_haplotype_distortion.py):
# per haplotype the called / distorted / strong bins, max leakage-contamination-|cov|, first and last distorted bin,
# modal pCLAI cluster; plus the per-donor fold. Same step as IQCK job 46771931 (2026-09-09), which ran without a
# driver; this is that command, recorded.  $1 = region chr:lo-hi, $2 = tag  -> analysis/region/<tag>/<tag>.distortion.{haplotypes,donors}.tsv
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
REGION="$1"; TAG="$2"; R=$D/analysis/region/$TAG; mkdir -p "$R"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $REGION  $TAG"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_haplotype_distortion.py "$D/pclai" "$R/$TAG" --region "$REGION"
