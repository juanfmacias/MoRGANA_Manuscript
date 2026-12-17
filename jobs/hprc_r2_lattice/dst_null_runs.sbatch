#!/bin/bash -l
#SBATCH --job-name=goss_runs
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_runs_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_runs_%j.out
#
# Hit list of significant D_ST runs for one metric, with the driving ancestry. $1 = metric.
# Replaces the top_runs.<metric>.tsv from dst_null_extract.py, whose top-200 was a tie at the
# q floor with arbitrary order, no `end`, and no cluster information.
#
# RECORD CHECKED 2026-09-05: no canonical wrapper exists for this; follows the pattern of the
# other analysis drivers in this directory written today.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05):
#   analysis/null/cohort.dst_null.<metric>.parquet = one row per scored GRCh38 interval with
#   dst_value, empirical p and BH q from the (k, n)-matched permutation null.
#   analysis/cohort.dst_<metric>.parquet = the observed partition, carrying a per-ancestry-
#   cluster mean column for each of the four pCLAI centroids -- the columns that say WHICH
#   ancestry a hit belongs to. Autosomes only.
#   2026-09-05 run: 194 haplotypes / 97 donors. Leakage: 378,132 scored, 65,665 at q<0.05
#     forming 28,956 contiguous runs (job 46609902).
#   2026-09-08 run (jobs 46708705/08/11/14/17, each chained after its metric's null): 456
#     haplotypes / 228 donors. Counts recorded in HPRC_r2_lattice_batches01-10.md.
#
# 32G: two parquets of 10-35 MB joined on three keys.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
M="$1"; QTY="${2:-value}"   # value | presence (null under analysis/null/presence/)
NDIR="$D/analysis/null"; [ "$QTY" = presence ] && NDIR="$D/analysis/null/presence"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   quantity $QTY"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/dst_null_runs.py \
  "$NDIR/cohort.dst_null.${M}.parquet" \
  "$D/analysis/cohort.dst_${M}.parquet" \
  "$NDIR/explore/hits.${M}" --q 0.05
