#!/bin/bash -l
#SBATCH --job-name=goss_cvbin
#SBATCH --mem=96G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cvbin_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cvbin_%j.out
# ClinVar P/LP against HG002_mat's distorted intervals at 250 bp, with the 1 kb call beside it
# (scripts/clinvar_at_bin.py). Juan, 2026-09-18.
#
# The ClinVar side is read from the cohort's parsed table purely for its PARSE -- contig/pos/sig_class/stars/gene
# -- and every cohort column (D_ST, q, per-cluster) is ignored, because those are 1 kb and 464-haplotype
# quantities and mixing them into a single-haplotype 250 bp statement is exactly the error this is meant to avoid.
#
# 96G: 4.47M ClinVar records joined to 11.7M reference bins at 250 bp and 2.9M at 1 kb.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/clinvar_at_bin.py \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/clinvar.20260905.dst.parquet \
  "$D/bin250/HG002_mat.motifs.parquet" 250 \
  "$D/bin1000/HG002_mat.motifs.parquet" 1000 \
  "$D/analysis"
