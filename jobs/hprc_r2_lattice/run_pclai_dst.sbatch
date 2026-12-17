#!/bin/bash -l
#SBATCH --job-name=goss_dst
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
# Stage B of D_ST: variance partition per reference interval, grouped by LOCAL ancestry.
# Unit is the HAPLOTYPE, no donor nesting (Juan 2026-08-15). Reads EVERY pclai_metrics
# parquet in $D/pclai -- the cohort is whatever stage A has written.
#
# SIZING HISTORY, all measured:
#   batch01, 48 haplotypes:  peaked 33 GB (200G requested, heavily over)
#   194 haplotypes:          peaked 140-151 GB across the five metrics (46362103-07) at 250G
#   456 haplotypes (2026-09-08, Juan: "redo the DST arm at 464 too"; 464 - 2 without pCLAI
#     - 6 pending a version decision): 2.35x the rows -> ~355 GB projected; ran at 400G and the
#     single eager collect of 1.22e9 rows CORRUPTED the tables (segfault, n_hap 120,372, 25 Mb
#     "bins"). pclai_dst.py now rolls up PER CONTIG (2026-09-08).
#   per-contig, validated chr8 x 456 (46738641): 64.6M observations, whole job 18.5 GB
#     including the single-pass control; chr1 is 1.72x chr8 -> ~32 GB projected peak. 64G = 2x.
#     Wall: 8m17s for chr8 chunked (dominated by the 456-file scan per contig) -> ~2-3 h for
#     22 autosomes; 8 h kept.
# Do not carry a small cohort's number forward; that OOM'd the cohort roll-up on 08-29.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
M="$1"
echo "=== D_ST metric: $M ==="
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_dst.py \
  "$D/pclai" "$D/analysis/cohort.dst_${M}.parquet" --metric "$M"
