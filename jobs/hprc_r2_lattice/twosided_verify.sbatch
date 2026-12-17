#!/bin/bash -l
#SBATCH --job-name=goss_2sver
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_2sver_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_2sver_%j.out
#
# VERIFICATION, not a pipeline stage. pclai_dst.py's indicator became |y| >= HI (Juan
# 2026-09-05, "make it two-sided"). Prove that is a no-op on the four bounded metrics by
# showing min(y) >= 0 for each over every row, so only coverage imbalance needs a re-run.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): stage A
# pclai_metrics.parquet = per GRCh38 1 kb reference bin, one row per bin per haplotype, with
# the distortion metrics, the local-ancestry cluster where pCLAI called one, and
# is_definitional. 194 haplotypes / 97 donors. Autosomes only. Expect 518,898,649 rows after
# the ancestry-called, non-definitional filter (matches job 46604921 exactly).
#
# 128G, from job 46604921: same scan, same filter, peaked at 39 GB.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_twosided_verify.py "$D/pclai"
