#!/bin/bash -l
#SBATCH --job-name=goss_hprcgate
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=Logs/gate-%j.out
#SBATCH --error=Logs/gate-%j.err
set -euo pipefail
# $1 = manifest (optional; default inside gate_hprc.py is the batches 01-04 manifest).
# 2026-09-08: batches 05-10 gated with Parameters/hprc_r2_new268_manifest.tsv.
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/gate_hprc.py "$@"
