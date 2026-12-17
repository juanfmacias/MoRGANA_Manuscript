#!/bin/bash -l
#SBATCH --job-name=goss_prop
#SBATCH --mem=96G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_prop_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_prop_%j.out
# Propagate the 1 kb cohort tables onto the 250 bp grid so Argos can show them beside a 250 bp graph
# (scripts/propagate_bins.py). Juan, 2026-09-18.
#
# These are INHERITED values, not measured ones: D_ST needs the 456-haplotype cohort and the cohort is at 1 kb, so
# each 250 bp bin carries the statement made about the kilobase containing it. Every row is stamped
# `source_bin_size=1000, propagated=true` and the file names say `.250bp_propagated.`; the names still match the
# patterns Argos globs (*dst_is_distorted*, *pct_by_cluster*).
#
# dbSNP is NOT propagated here. Its columns are COUNTS per bin, and a propagated count is the parent kilobase's
# count repeated on four children -- summing it over the fine grid inflates it 4x. If those counts are wanted at
# 250 bp they should be recounted from the VCF, not inherited.
#
# 96G: cohort.pct_by_cluster is the long one -- 2.9M bins x 4 clusters, fanning out to ~46.6M rows.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/propagate_bins.py
A=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis
O=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep/bin250
FAI=/scratch/twlab/Juan/MAB_Dev/minibwa_idx/hg38.primary25.fa.fai
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S" "$A/cohort.dst_is_distorted.parquet"  1000 250 "$O/cohort.dst_is_distorted.250bp_propagated.parquet" --fai "$FAI"
"$ENV/bin/python" -u "$S" "$A/cohort.pct_by_cluster.parquet"    1000 250 "$O/cohort.pct_by_cluster.250bp_propagated.parquet" --fai "$FAI"
