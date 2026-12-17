#!/bin/bash -l
#SBATCH --job-name=goss_dstelem
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=Logs/dstelem-%j.out
#SBATCH --error=Logs/dstelem-%j.err
# 16G: measured 4.0 GB peak, 1:08, at 456 haplotypes (46927463, 2026-09-10); the 128G it carried was never justified.
set -euo pipefail
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/dst_per_element.py
