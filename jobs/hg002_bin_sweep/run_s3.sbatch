#!/bin/bash -l
#SBATCH --job-name=goss_sweep_s3
#SBATCH --mem=120G
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s3_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sweep_s3_%A_%a.out
# Bin-size sweep, standard packet STAGE 3 (cohort roll-up), one task per ARM.
#
# ONE ARM PER ROLL-UP, DELIBERATELY. The four arms are four different coordinate grids; pooling them would average
# incompatible bins and is the one thing this dataset must not do. With a single haplotype per arm the roll-up is
# degenerate by design -- recurrence over n=1 -- and is run anyway because the standard packet is a fixed sequence,
# not a menu (Juan's ruling): the cohort tables are what every downstream comparison reads.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
OUT=/scratch/twlab/Juan/GOSSAMER_Data/hg002_bin_sweep
read ARM BIN GRAPH < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== HG002_mat  arm $ARM  bin $BIN  stage 3 ==="; hostname; date
# `cohort` takes the motif tables themselves, not a directory, and has no bin-size argument -- it works on
# whatever grid those tables are on, which is why the arms must never be globbed together.
echo "motif tables in this arm: $(ls $OUT/$ARM/*.motifs.parquet | wc -l)"
"$ENV/bin/gossamer" cohort $OUT/$ARM/*.motifs.parquet --min-assemblies 1 \
    -o "$OUT/$ARM/cohort_recurrence.parquet"
