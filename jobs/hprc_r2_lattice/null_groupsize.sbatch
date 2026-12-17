#!/bin/bash -l
#SBATCH --job-name=goss_grpsz
#SBATCH --mem=200G
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_grpsz_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_grpsz_%j.out
#
# DIAGNOSTIC. Tests whether group-size composition explains the observed-below-null gap that
# job 46606176 found at sparse bins (obs/null median ratio monotone in n_hap, crossing 1 near
# n_hap 120). Two parts: does permutation change k / effective-k / n at all, and does the gap
# survive matching on them. Five ladder strata, three failing and two working as controls.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-05): pclai_metrics.parquet =
# per GRCh38 1 kb reference bin, one row per bin per haplotype, with distortion metrics, the
# pCLAI local-ancestry cluster where one was called, is_definitional. 194 haplotypes / 97
# donors, autosomes only, four ancestry clusters of which each haplotype uses 2-3 along its
# genome. cohort.dst_ref_align_source_leakage.parquet = the observed partition, 378,146 scored
# intervals, whose n_hap and n_clusters define the strata being tested.
#
# 200G / 8 cpu: job 46606176 did the same scan plus 100 replicates and stayed inside 250G;
# this samples fewer intervals and runs 40 replicates.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_null_groupsize.py \
  "$D/pclai" "$D/analysis/cohort.dst_ref_align_source_leakage.parquet" \
  "$D/analysis/null/groupsize.ref_align_source_leakage" \
  --metric ref_align_source_leakage --reps 40 --seed 12345 --per-stratum 8000
