#!/bin/bash -l
#SBATCH --job-name=goss_fig6p
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_fig6p_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_fig6p_%j.out
# Block-permutation p-values for Figure 6 B-G (scripts/fig6_block_permutation.py). FATA's request via Juan,
# 2026-09-20. Circular rotation of the class indicator per chromosome; the null is that a class's placement is
# independent of the recurrence x D_ST field given its own spatial structure.
#
# The rotation is chosen over a fixed block because FATA MEASURED the pseudo-replication (median inflation 1.4x,
# max 8.2x, class-dependent) rather than assuming the ~100x we both first guessed from the pCLAI window; a fixed
# 100 kb block would impose one scale on twelve classes with different structure.
#
# 8G/1h, right-sized from the first full run (job 48002082, 10,000 perms x 12 classes): 3m18s wall, in-script
# peak RSS 1.0 GiB. seff reported 609 MB for the same job -- it samples too slowly, so the script's own
# getrusage print is the number to size from. The field is ~180k rows held as numpy arrays and a rotation is a
# per-chromosome concatenate plus two bincounts, so cost scales with --perms, not with memory.
# A REDUCED --perms RUN MUST NOT LAND ON THE CANONICAL PATH. A 200-rotation smoke test once overwrote the
# 10,000-rotation tables here and they had to be regenerated (job 48004480 clobbering 48002631). Anything other
# than the full 10,000 is refused unless OUT is given explicitly, e.g.
#   OUT=$SCRATCH/fig6_perm_smoke sbatch fig6_block_permutation.sbatch --perms 200
#   Usage: sbatch fig6_block_permutation.sbatch [--perms 10000] [--seed 20260920]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
CANON=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/fig6_perm
OUT="${OUT:-$CANON}"
if [[ "$OUT" == "$CANON" && "$*" == *--perms* && "$*" != *"--perms 10000"* ]]; then
  echo "REFUSING: --perms other than 10000 would overwrite the canonical tables in $CANON." >&2
  echo "Set OUT=<somewhere else> for a reduced run." >&2
  exit 1
fi
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)  out $OUT  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/fig6_block_permutation.py \
  /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice "$OUT" "$@"
