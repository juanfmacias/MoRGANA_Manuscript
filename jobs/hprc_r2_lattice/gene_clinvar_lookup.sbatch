#!/bin/bash -l
#SBATCH --job-name=goss_genelookup
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_genelookup_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_genelookup_%j.out
# One gene's ClinVar records against the D_ST / recurrence layer, bin by bin (Juan, 2026-09-12: "let's explore
# SORD more"). Same shape as dst_clinvar_omim_cases.sbatch (the packet's record for these look-ups); no
# run_Batch_* wrapper in JuanMacias_General_Code covers this step (checked 2026-09-12).
# Usage: sbatch gene_clinvar_lookup.sbatch <GENE_NAME>      4G: SORD run used 1.02 GB / 33 s (job 47117828); the GTF is read once
set -euo pipefail
GENE="${1:?gene name required}"
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  gene $GENE  $(date)"
"$ENV/bin/python" -u "$S/gene_clinvar_lookup.py" "$GENE"
ls -la /scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network/genes/ | awk -v g="$GENE" 'index($9, g".")==1 {print $5, $9}'
