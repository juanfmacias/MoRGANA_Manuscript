#!/bin/bash -l
#SBATCH --job-name=goss_fdiff
#SBATCH --mem=96G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=Logs/fdiff-%j.out
#SBATCH --error=Logs/fdiff-%j.err
set -euo pipefail
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/full_diff.py
