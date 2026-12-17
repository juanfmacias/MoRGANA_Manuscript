#!/bin/bash -l
#SBATCH --job-name=goss_haporder
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_haporder_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_haporder_%j.out
# One-off inspection: which of dipcall's hap1 / hap2 is the maternal vs paternal hg002v1.1 assembly? The
# v5.0q truth GT is phased hap1|hap2, so the phase-aware carrier view needs this. Reads the query
# (assembly contig) names at the head of the two hap BAMs; nothing is written but this log.
set -euo pipefail
B=/ref/twlab/data/Common_References/HG002_NA24385_son_v5.0q/dipcall_output/GRCh38_HG2-T2TQ100-V1.1_dipcall-z2k
for h in hap1 hap2; do
  echo "=== $h.bam: query names of the first alignment records ==="
  gzip -dc "$B.$h.bam" | head -c 20000000 | strings -n 8 | grep -v -E "^@|_random|chrUn|_alt|^chr[0-9XYM]+$|^[ACGTN]+$" | grep -E "MATERNAL|PATERNAL|_mat|_pat|^chr|^h[12]" | head -5 || true
  echo "--- counts of MATERNAL / PATERNAL tokens in the first 20 MB ---"
  gzip -dc "$B.$h.bam" | head -c 20000000 | strings -n 8 | grep -c "MATERNAL" || true
  gzip -dc "$B.$h.bam" | head -c 20000000 | strings -n 8 | grep -c "PATERNAL" || true
done
