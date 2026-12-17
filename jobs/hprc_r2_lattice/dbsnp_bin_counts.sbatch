#!/bin/bash -l
#SBATCH --job-name=goss_dbsnp
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dbsnp_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dbsnp_%j.out
# dbSNP build 154 (GRCh38.p12, /scratch/twlab/genome/hg38/dbSNP/GCF_000001405.38.chrom.gz, 17 GB,
# chr-named contigs) -> per 1 kb bin counts: all records, SNVs (VC=SNV), COMMON-flagged (MAF >= 1% in
# at least one 1000 Genomes population). One streaming pass; assembly-independent GRCh38 table written to
# GOSSAMER_Data/refs/dbsnp_b154_bins.1kb.tsv, which dbsnp_intersect.py converts to the canonical columnar table and removes. Juan, 2026-09-10.
# Measured 2026-09-11 (job 46928304): 56 min, 2.57 GB peak for 701M records -> 4G / 2 h.
set -euo pipefail
SRC=/scratch/twlab/genome/hg38/dbSNP/GCF_000001405.38.chrom.gz
OUT=/scratch/twlab/Juan/GOSSAMER_Data/refs/dbsnp_b154_bins.1kb.tsv
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
zcat "$SRC" | head -20 | grep -E "^##(fileDate|dbSNP_BUILD_ID|reference)=" || true
SECONDS=0
zcat "$SRC" | awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ { if ($1 !~ /^chr([0-9]+|X|Y|M)$/) next; b = int(($2 - 1) / 1000) * 1000; k = $1 "\t" b; n[k]++; if ($8 ~ /(^|;)VC=SNV(;|$)/) s[k]++; if ($8 ~ /(^|;)COMMON(;|$)/) c[k]++; if ($8 ~ /(^|;)COMMON(;|$)/ && $8 ~ /(^|;)VC=SNV(;|$)/) cs[k]++ } END { print "contig", "start", "n_all", "n_snv", "n_common", "n_common_snv"; for (k in n) print k, n[k], s[k] + 0, c[k] + 0, cs[k] + 0 }' > "$OUT.tmp"
mv -f "$OUT.tmp" "$OUT"
echo "done in $((SECONDS/60))m$((SECONDS%60))s: $(($(wc -l < "$OUT") - 1)) bins -> $OUT"
awk -F'\t' 'NR>1{a+=$3; s+=$4; c+=$5} END{printf "records binned: %d  SNV %d  COMMON %d\n", a, s, c}' "$OUT"
