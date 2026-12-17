#!/bin/bash -l
#SBATCH --job-name=goss_cov2s
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cov2s_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_cov2s_%j.out
#
# DIAGNOSTIC. ref_align_coverage_imbalance is log2(Observed/Expected), symmetric about 0.
# pclai_dst.py's indicator is `y >= HI`, which on a log-ratio catches only absorption and is
# blind to depletion. Measure the blind spot rather than assert it. dst_value is unaffected --
# variance partitioning is defined for any real-valued quantity.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): stage A
# pclai_metrics.parquet = per GRCh38 1 kb reference bin, one row per bin per haplotype, with
# distortion metrics, the local-ancestry cluster where pCLAI called one, and is_definitional.
# 194 haplotypes / 97 donors (ELN corrected 2026-09-05). Autosomes only after the sex-chromosome
# drop. Prior pass counted 527,457,737 autosomal rows with 518,898,649 ancestry-called, so this
# filtered scan should land near 519M minus the definitional share.
#
# 128G, from job 46604225: the same full scan over these files peaked at 92 GB.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_cov_twosided.py \
  "$D/pclai" --hi 0.5
