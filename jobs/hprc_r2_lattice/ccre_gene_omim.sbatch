#!/bin/bash -l
#SBATCH --job-name=goss_cgo
#SBATCH --mem=160G
#SBATCH --cpus-per-task=4
#SBATCH --time=03:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cgo_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cgo_%j.out
# cCRE -> gene -> OMIM, element-first (scripts/ccre_gene_omim.py). Juan, 2026-09-20.
#
# Distinct from dst_clinvar_network.py, which is variant-first and therefore keeps only the 5,596 cCREs that
# contain a ClinVar record. Here every one of the ~1.77M SCREEN cCREs is a candidate and ClinVar never selects
# anything -- it annotates each gene with its genome-wide P/LP count as context.
#
# 160G: 1.77M cCREs exploded to 1 kb bins, then the differentiated subset windowed +-50 kb and joined to GENCODE
# TSSs. The window explosion is the peak and scales with how many cCREs come out differentiated.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/ccre_gene_omim.py \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/ccre_gene_omim
