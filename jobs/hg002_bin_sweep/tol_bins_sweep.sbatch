#!/bin/bash -l
#SBATCH --job-name=goss_tolsw
#SBATCH --mem=260G
#SBATCH --cpus-per-task=4
#SBATCH --time=06:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tolsw_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tolsw_%j.out
# Hold the GRID fixed at 250 bp and move the straddle tolerance (scripts/tol_bins_sweep.py). Juan, 2026-09-17.
# The bin-size sweep confounds the two -- refining the grid narrows `tol_bins x bin_size` at the same time -- and
# this is the cheap way to separate them: one arm, one graph load, four tolerances.
#
# Tolerances 1 / 2 / 4 / 8 = +-250 / 500 / 1000 / 2000 bp. The two reference points: +-1000 bp is the window
# bin1000 ran at (tol 1 x 1 kb), and the fragment is ~356 bp, so +-250 is INSIDE one fragment and +-500 is just
# outside it. If the dial matters anywhere it matters across that boundary.
#
# 260G/6h: stage 1 at bin250 peaked 186.5 GB (job 47598793_3) and that included motifs and the TSV writes, which
# this does not do; against that it re-runs the two bundles four times off ONE loaded graph, so the graph stays
# resident throughout. Right-size from the script's own printed peak RSS, not from seff.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/tol_bins_sweep.py \
  /scratch/twlab/Juan/MoRGANA_Data/Standardized_Workflows_Dev/12_HG002_bin_sweep/genomewide/bin250/combined/graph \
  HG002_mat 250 /scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep/analysis --tol 1 2 4 8
