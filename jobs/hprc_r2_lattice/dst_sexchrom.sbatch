#!/bin/bash -l
#SBATCH --job-name=goss_sexchr
#SBATCH --mem=24G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sexchr_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sexchr_%j.out
#
# DIAGNOSTIC, not a pipeline stage: the D_ST exploration found 22 contigs -- autosomes only.
# This walks motifs -> pclai_metrics -> cohort.dst_* and says where chrX/chrY are lost, and
# whether that is a stated limit of the pCLAI ancestry data or a silent drop.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): stage A
# pclai_metrics.parquet = per GRCh38 1 kb reference bin, one row per bin for THIS haplotype
# carrying its distortion metrics, its local-ancestry cluster where pCLAI called one, and the
# is_definitional flag. ELN records 2,918,737 bins/hap with 2,710,638 (92.9%) ancestry-called.
# If chrX/chrY bins are in that 2.92M with a null cluster, the D_ST absence is expected. If
# they are not in the 2.92M at all, they were dropped earlier and that is a finding.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/dst_sexchrom_trace.py "$D" --n 3
