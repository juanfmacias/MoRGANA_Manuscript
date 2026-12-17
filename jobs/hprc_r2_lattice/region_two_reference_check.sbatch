#!/bin/bash -l
#SBATCH --job-name=goss_tworef
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tworef_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_tworef_%j.out
# Same reads, same donor bins, two references (GRCh38 lattice graph vs T2T-CHM13v2 lattice graph) for one HG002
# haplotype: does the region's off-locus flow exist against CHM13 as it does against GRCh38?
# scripts/region_two_reference_check.py; IQCK ran it as bare jobs 46815185/46815186 (2026-09-09) -- this is that
# command, recorded.   Usage: sbatch region_two_reference_check.sbatch <HG002_mat|HG002_pat> <region chr:lo-hi>
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
ASM="$1"; REGION="$2"
ROOT_A=/scratch/twlab/Juan/HPRC_r2/MoRGANA/batch01/$ASM/combined/graph          # GRCh38 arm (2026-08-09)
ROOT_B=/scratch/twlab/Juan/HPRC_r2/MoRGANA/HG002_chm13/$ASM/combined/graph      # CHM13 arm, same tiled reads (2026-08-10)
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $ASM  $REGION"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_two_reference_check.py "$ROOT_A" "$ROOT_B" GRCh38 CHM13 "$ASM" --region "$REGION" --tol 1
