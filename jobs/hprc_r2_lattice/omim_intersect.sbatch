#!/bin/bash -l
#SBATCH --job-name=goss_omim
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_omim_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_omim_%j.out
# OMIM intersection of the genes under significant D_ST runs (Juan, 2026-09-10). Step 1 makes sure the
# VALUE-quantity gene tables exist (only the presence ones had been built); step 2 joins both sets to
# OMIM genemap2 (GRCh38, 2026-08-08 download) on Ensembl gene id and writes per-gene tables + a summary
# with a length-adjusted expectation. 16G: the GTF (60k gene bodies) and ~19k OMIM rows.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
GTF=/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf
OMIM=/ref/twlab/data/Common_References/GRCh38_Annotations/genemap2.txt
[ -s "$OMIM" ] || { echo "ERROR: OMIM genemap2 not readable: $OMIM" >&2; exit 1; }
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo "== step 1: value-quantity gene tables"
for H in "$D"/analysis/null/explore/hits.*.all_runs.tsv; do
  M=$(basename "$H" .all_runs.tsv); M=${M#hits.}
  [ -s "$D/analysis/null/explore/genes.$M.genes.tsv" ] && { echo "  $M: present"; continue; }
  "$ENV/bin/python" "$S/dst_hits_genes.py" "$H" "$GTF" "$D/analysis/null/explore/genes.$M" --q 0.05 | grep -E "runs with|overlaps|-> .*genes.tsv"
done
echo; echo "== step 2: OMIM intersection"
"$ENV/bin/python" -u "$S/omim_intersect.py" "$OMIM" "$GTF" "$D/analysis/null" /scratch/twlab/Juan/GOSSAMER_Data/refs
