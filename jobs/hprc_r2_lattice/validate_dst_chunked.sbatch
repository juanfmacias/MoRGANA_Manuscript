#!/bin/bash -l
#SBATCH --job-name=goss_dstval
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstval_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dstval_%j.out
#
# VALIDATION of the per-contig pclai_dst.py (2026-09-08) against its own single pass, on one
# chromosome at the full 456 haplotypes, BEFORE the arm is re-run. $1 = metric (default leakage),
# $2 = chromosome (default chr8: a mid-size submetacentric autosome, ~1/21 of the rows. NOT
# chr21 -- Juan, 2026-09-08, on the first attempt: the acrocentrics are NOT representative;
# their p-arms are rDNA/satellite that legitimately align to several chromosomes, and chr21 is
# the smallest autosome, so a pass there exercises neither the typical statistic nor the
# typical memory. The chr21 runs 46736133/46738245 are superseded by this one.)
#
# Two invocations, identical except --no-chunk; outputs to a hidden scratch dir that is deleted
# on pass (one canonical version of every output -- Juan 2026-09-06) and kept on failure.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-08): pclai/*.pclai_metrics
# = 456 files, one row per GRCh38 1 kb autosomal bin per haplotype, with the distortion metric
# and the pCLAI local-ancestry cluster. On chr8 that is ~145k bins x 456 = ~60M observations.
# Both runs must produce the SAME rows: same (contig,start,end) set, same n_hap (<= 456), same
# classes, and float columns within the RECORDED tolerance 1e-3 (pclai_dst_compare.py: exact on
# keys/counts/classes/null patterns, |delta| <= TOL on floats). 1e-3 is the criterion already
# in force for this statistic (pclai_dst_null.py identity check; Population_differentiation
# ELN): ss = sq - s^2/n cancels, so summation order alone moves dst by up to ~1e-5, and 1e-3 is
# where a discrepancy could move a rank. Run 46736133 wrongly demanded bit-exact .equals().
# COMPARE_ONLY=1 re-runs just the comparison on the kept scratch of a failed run.
#
# 96G: chr8 single pass ~60M rows in memory (chr21 x 456 = 17M rows peaked at 1.8 GB), far
# below the 1.2e9 that misbehaved.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
M="${1:-ref_align_source_leakage}"; C="${2:-chr8}"
V=$D/analysis/.validate_dst; mkdir -p "$V"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   metric $M  chrom $C"
if [ "${COMPARE_ONLY:-0}" = 1 ]; then
  echo "COMPARE_ONLY: reusing kept scratch in $V (no recompute)"
else
SECONDS=0
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_dst.py \
  "$D/pclai" "$V/chunked.parquet" --metric "$M" --chrom "$C" > "$V/chunked.log" 2>&1
echo "chunked   : $((SECONDS/60))m$((SECONDS%60))s"; SECONDS=0
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_dst.py \
  "$D/pclai" "$V/single.parquet" --metric "$M" --chrom "$C" --no-chunk > "$V/single.log" 2>&1
echo "single    : $((SECONDS/60))m$((SECONDS%60))s"
fi
grep -E "reference intervals|observations" "$V/chunked.log" "$V/single.log" | sed 's|^.*/\.validate_dst/||'

rc=0
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_dst_compare.py \
  "$V/chunked.parquet" "$V/single.parquet" --tol "${TOL:-1e-3}" || rc=$?
if [ $rc -eq 0 ]; then rm -rf "$V"; echo "scratch removed: $V"; else echo "scratch kept: $V"; fi
exit $rc
