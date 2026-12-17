#!/bin/bash -l
#SBATCH --job-name=goss_clinnet
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinnet_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_clinnet_%j.out
# Interval -> ClinVar variant -> feature (gene / cCRE) -> gene -> OMIM network over the distorted GRCh38 bins
# of the HPRC r2 lattice cohort (recurrence over 464 haplotypes, D_ST over 456). Juan, 2026-09-12.
# Regulatory distance thresholds: PLS 2,000 bp; pELS / dELS 50,000 bp (both parameters; the nearest-TSS
# distance distribution per class is emitted so they can be derived). 48G: ClinVar 4.5M records, genes
# and 1.77M cCREs exploded to bins, a 200 kb TSS scan around every cCRE that holds a variant.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
O=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
"$ENV/bin/python" -u "$S/dst_clinvar_network.py" --pls-dist 2000 --els-dist 50000 --max-scan 200000
for f in net_intervals net_variants net_variant_gene net_variant_ccre net_ccre_gene; do gzip -f "$O/$f.tsv"; done
ls -la "$O" | awk 'NR>1{print $5, $9}'
