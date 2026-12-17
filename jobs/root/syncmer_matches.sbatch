#!/bin/bash -l
#SBATCH --job-name=goss_syncm
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_syncm_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_syncm_%j.out
# Shared syncmers between two intervals (scripts/syncmer_matches.py) — the dotplot's input, and the acceptance
# check for the sidecar built by interval_syncmers.sbatch.
#
# 32G/30min: the read is a predicate-pushed scan of one chromosome's row groups out of a ~1.7 GB parquet, then an
# explode of two intervals' anchors. A whole-chromosome pair is the largest thing this is meant for; a genome-wide
# self-join is NOT what this script does.
#   Usage: sbatch syncmer_matches.sbatch <syncmers.parquet> <chrA:s-e> <chrB:s-e> <out.tsv> \
#                                        [--max-mult 20] [--space REF] [--b-parquet <p> --b-space <asm>]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/syncmer_matches.py "$@"
