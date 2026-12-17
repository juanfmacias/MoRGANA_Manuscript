#!/bin/bash -l
#SBATCH --job-name=goss_audit
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --output=Logs/audit-%j.out
#SBATCH --error=Logs/audit-%j.err
set -euo pipefail
/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env/bin/python \
  /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/drivers/hprc_r2_lattice/audit_donors.py
