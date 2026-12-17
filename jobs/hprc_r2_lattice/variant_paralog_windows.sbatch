#!/bin/bash -l
#SBATCH --job-name=goss_varwin
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_varwin_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_varwin_%j.out
# Base-resolution follow-up of a region analysis (scripts/variant_paralog_windows.py): are the gene's ClinVar records at
# positions from which reads flow to the paralog (inside an aligned piece, and with the haplotype's PSV alleles making
# a read window prefer or tie with the paralog), or merely in a leaking bin? Juan, 2026-09-12 (SORD).
#   Usage: sbatch variant_paralog_windows.sbatch <tag> <psv table name in the region dir> <GENE> [extra args, e.g. --tiers PLP,VUS]
#   Needs: <tag>.psv_alleles.tsv and <tag>.along_region.tsv in the region dir, the PSV table's .paf beside it,
#          analysis/clinvar/network/genes/<GENE>.records.tsv (gene_clinvar_lookup.sbatch)
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
TAG="$1"; PSV="$2"; GENE="$3"; shift 3
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $TAG  $PSV  $GENE  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/variant_paralog_windows.py "$TAG" "$PSV" "$D/analysis/clinvar/network/genes/$GENE.records.tsv" "$@"
