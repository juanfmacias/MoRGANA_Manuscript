#!/bin/bash -l
#SBATCH --job-name=goss_gimpcohort
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:40:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gimpcohort_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gimpcohort_%j.out
# Cohort consensus of the per-haplotype gene_improvement tables (scripts/gene_improvement_cohort.py <analysis_dir>):
# per gene and axis, the mean improvement over the haplotypes whose partition cleared its gate, locus / exon / intron.
# The same script wrote lattice_cohort_hprc's and all_donors' cohort.gene_improvement.tsv; recorded here as a driver
# for the hprc_r2_lattice packet (Juan via FATA, 2026-09-13). 64G: 464 x 26 MB TSVs read into one frame.
#   Usage: sbatch [--dependency=afterok:<arrays>] gene_improvement_cohort.sbatch      -> hprc_r2_lattice/analysis/cohort.gene_improvement.tsv
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo "per-haplotype tables present: $(ls $D/analysis/*.gene_improvement.tsv | grep -v '/cohort\.' | wc -l)"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/gene_improvement_cohort.py "$D/analysis"
ls -la "$D/analysis/cohort.gene_improvement.tsv" | awk '{print $5, $9}'
