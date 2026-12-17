#!/bin/bash -l
#SBATCH --job-name=goss_keychk
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_keychk_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_keychk_%j.out
#
# DIAGNOSTIC, not a pipeline stage. The 456-haplotype D_ST tables report 4,190,243 reference
# intervals; the 194 run had 2,740,609 and GRCh38's autosomes hold only ~2.88M 1 kb bins. Three
# nulls then failed their identity check (unpermuted partition != table dst_value). This
# localises whether the (contig,start,end) key is split between old and new files, and where
# the split originates (MoRGANA graph vs stage A).
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-08): pclai/*.pclai_metrics
# = per haplotype, one row per GRCh38 1 kb autosomal bin (start a multiple of 1000, end =
# start+1000) with metrics + pCLAI cluster; 456 files. Every haplotype should cover the SAME
# bin grid, so the union of keys over 456 files should be at most ~2.88M and close to the
# 194-run union of 2,740,609. cohort.dst_ref_align_source_leakage.parquet (456 version,
# 46708703) = one row per key, n_hap <= 456.
#
# 128G. First attempt (46732345) OOM'd at 64 G: it concatenated all 456 files' keys before
# de-duplicating -- 1.26e9 rows, not the ~5 GB I had written -- and buffered stdout died with
# it, so nothing printed. Now a running union (working set ~2 genomes of keys) and python -u.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_key_consistency.py \
  "$D" "$D/Parameters/hprc_r2_manifest.tsv" "$D/Parameters/hprc_r2_new268_manifest.tsv"
