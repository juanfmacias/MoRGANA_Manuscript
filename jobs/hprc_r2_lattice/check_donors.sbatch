#!/bin/bash -l
#SBATCH --job-name=goss_ckdon
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --output=Logs/ckdon-%j.out
#SBATCH --error=Logs/ckdon-%j.err
set -euo pipefail
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/check_donors.py
