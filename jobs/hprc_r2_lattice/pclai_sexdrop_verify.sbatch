#!/bin/bash -l
#SBATCH --job-name=goss_sexver
#SBATCH --mem=200G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sexver_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sexver_%j.out
#
# VERIFICATION, not a pipeline stage. Juan 2026-09-05: "for PCLAI considerations let us drop
# the sex chromosomes." The drop was added to pclai_prepare.py and pclai_dst.py. This proves
# it changes no existing number -- every chrX/chrY bin in all 192 prep files must have a NULL
# ancestry cluster, which is what pclai_dst.py already filtered on.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): stage A
# pclai_metrics.parquet = per GRCh38 1 kb reference bin, one row per bin for that haplotype,
# carrying distortion metrics, the local-ancestry cluster where pCLAI called one, and
# is_definitional. ELN records 2,918,737 bins/hap, 2,710,638 (92.9%) ancestry-called, 192
# haplotypes. Expect ~192 x 2.92M = ~560M rows, of which ~29.5M are chrX/chrY.
#
# 200G: the stage-B run over these same files at 192 haplotypes peaked at 140-151 GB
# (46362103-07). This scans the same rows but aggregates to a handful of groups, so it should
# sit well under that -- seff it and size the next one down.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_sexdrop_verify.py "$D/pclai"
