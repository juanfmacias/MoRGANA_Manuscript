#!/bin/bash -l
#SBATCH --job-name=goss_dstnull
#SBATCH --mem=250G
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstnull_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstnull_%j.out
#
# Permutation null for D_ST. $1 = metric.
#
# Track-level permutation: one global derangement of the 194 haplotypes per replicate,
# reassigning each haplotype's ENTIRE ancestry track. Preserves the ~100 kb pCLAI window
# autocorrelation the ELN flags, and each haplotype's own distortion profile. Stratified on
# (n_clusters, n_hap bin) because the exploration showed n_hap is the confounder.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05):
#   pclai/*.pclai_metrics.parquet = per GRCh38 1 kb reference bin, one row per bin per
#   haplotype, carrying distortion metrics, the pCLAI local-ancestry cluster where one was
#   called, and is_definitional. 194 haplotypes / 97 donors (ELN corrected 2026-09-05),
#   autosomes only. 518,898,649 ancestry-called non-definitional rows for leakage and coverage
#   imbalance, 518,889,306 for contamination and the two motif indicators (job 46605423).
#   analysis/cohort.dst_<metric>.parquet = the OBSERVED variance partition per interval, the
#   quantity the null must reproduce exactly when unpermuted -- the script asserts that
#   (IDENTITY CHECK) and refuses to continue if it does not.
#
# 250G / 8 cpu: matches the stage-B runs over the same files (46362103-07 peaked 140-151 GB).
# The permutation loop works on a sampled subset, so the ceiling is the initial filtered scan.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
M="$1"
REPS="${2:-100}"
CAP="${3:-25000}"   # intervals sampled per stratum to build the null ECDF
QTY="${4:-value}"    # value | presence -- presence writes under analysis/null/presence/ (2026-09-08)
NDIR="$D/analysis/null"; [ "$QTY" = presence ] && NDIR="$D/analysis/null/presence"
mkdir -p "$NDIR"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo "=== permutation null: $M, quantity $QTY, $REPS replicates, cap $CAP/stratum ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_dst_null.py \
  "$D/pclai" "$D/analysis/cohort.dst_${M}.parquet" \
  "$NDIR/cohort.dst_null.${M}" \
  --metric "$M" --quantity "$QTY" --reps "$REPS" --seed 12345 --sample-cap "$CAP"
