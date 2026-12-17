#!/bin/bash -l
#SBATCH --job-name=goss_batcheff
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH --output=Logs/batcheff-%j.out
#SBATCH --error=Logs/batcheff-%j.err
set -euo pipefail
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/batch_effect.py
