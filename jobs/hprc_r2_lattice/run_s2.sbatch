#!/bin/bash -l
#SBATCH --job-name=goss_hprc_s2
#SBATCH --mem=80G
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
# HPRC r2 lattice, standard packet STAGE 2 (enrichment + per-element).
# Consumes the REFERENCE track only -- GRCh38 bins joined to GENCODE / SCREEN cCRE /
# RepeatMasker / CpG / GIAB, all of which are GRCh38. Donor coordinates are per-assembly
# and gene names do not exist there.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
read ASM GRAPH BATCH < <( sed -n ${SLURM_ARRAY_TASK_ID}p "$1" )
echo "=== $ASM ($BATCH) — stage 2, bin 1000 ==="
hostname
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/features_all_donors.py "$ASM" "$D" 1000
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/per_element_all_donors.py "$ASM" "$D" 1000
