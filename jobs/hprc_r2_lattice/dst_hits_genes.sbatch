#!/bin/bash -l
#SBATCH --job-name=goss_hitgenes
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_hitgenes_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_hitgenes_%j.out
# Genes under the significant D_ST runs, for every hit list in a null explore dir (Juan,
# 2026-09-09: "some interesting genes that show a high presence DST?"). $1 = quantity
# (value | presence, default presence). Loops over hits.<metric>.all_runs.tsv present at run time,
# overwrites genes.<metric>.{genes,run_gene}.tsv in place -- idempotent, re-run when more land.
# WHAT COMES OUT: per metric, one row per GENCODE v37 gene body overlapping a q<0.05 run, with
# the run statistics (best q, max D_ST, n_hap at that run, driving cluster) -- the JOIN, sorted.
# 32G: the first attempt (16G) cross-joined runs x genes per contig and was OOM-killed; the join now
# goes through the 1 kb grid (runs ~50k bins, gene bodies ~1.3M bins) and needs far less.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
GTF=/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf   # the packet's (per_element_all_donors.py)
[ -s "$GTF" ] || { echo "ERROR: GTF not readable: $GTF" >&2; exit 1; }
QTY="${1:-presence}"; NDIR="$D/analysis/null"; [ "$QTY" = presence ] && NDIR="$D/analysis/null/presence"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   quantity $QTY   dir $NDIR/explore"
n=0
for H in "$NDIR"/explore/hits.*.all_runs.tsv; do
  [ -s "$H" ] || continue
  M=$(basename "$H" .all_runs.tsv); M=${M#hits.}
  echo; echo "################ $M ($QTY) ################"
  "$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/dst_hits_genes.py "$H" "$GTF" "$NDIR/explore/genes.$M" --q 0.05
  n=$((n+1))
done
echo; echo "done: $n metric(s)  $(date)"
