#!/bin/bash -l
#SBATCH --job-name=goss_sweep_s1
#SBATCH --mem=200G
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s1_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s1_%A_%a.out
# HG002_mat bin-size sweep, standard packet STAGE 1 (metrics + motifs), one task per ARM.
#
# THE BIN SIZE COMES FROM THE MANIFEST, never a default: each arm's graph was BUILT at that bin size and passing
# anything else silently rescales every absolute metric. MoRGANA, 2026-09-15: the four arms share their BAMs by
# symlink, so a difference between arms is binning and nothing else.
#
# 200G/8h is a first ask for the 1000/500/250 arms only. process_donor peaks 110-130 GB on a 1 kb genome-wide
# graph; the 75 bp arm has 196.5M donor2ref edges against 25.4M at 1 kb (7.7x) and 40.4M donor bins, so it is NOT
# submitted from this envelope -- size it from the measured peaks of the three cheaper arms first.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
OUT=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep
read ARM BIN GRAPH < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== HG002_mat  arm $ARM  bin $BIN  (task $SLURM_ARRAY_TASK_ID) ==="; hostname; date
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/process_donor.py \
  HG002_mat "$GRAPH" "$BIN" "$OUT/$ARM"
