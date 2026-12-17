#!/bin/bash -l
#SBATCH --job-name=goss_gzip
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gzip_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gzip_%A_%a.out
# gzip the three per-haplotype "peekable" TSVs in place (Juan, 2026-09-09: "gzip them"). They are
# derived from the canonical parquets by the same run (cli.py: parquet first, TSVs seconds later)
# and nothing reads them programmatically; measured ratios 9.0x / 5.1x / 4.6x on HG00097_hap1.
#   sbatch --array=1-N%32 gzip_tsvs.sbatch <manifest.tsv>
# In place and idempotent: gzip writes <f>.gz and removes <f> only on success; a task that finds
# <f>.gz already present skips (and removes a leftover <f> only if the .gz tests clean).
set -euo pipefail
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
ASM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$1" | cut -f1)
cd "$D"
for f in "$ASM.motifs.tsv" "$ASM.annotations.donor.tsv" "$ASM.annotations.reference.tsv"; do
  if [ -s "$f.gz" ] && gzip -t "$f.gz"; then
    [ -e "$f" ] && { echo "  $f: .gz already present and valid, removing leftover original"; rm -f "$f"; } || echo "  $f.gz: already done"
    continue
  fi
  [ -s "$f" ] || { echo "  MISSING: $f"; continue; }
  s=$(stat -c %s "$f"); gzip -6 "$f"; gzip -t "$f.gz"; g=$(stat -c %s "$f.gz")
  echo "  $f: $s -> $g bytes"
done
echo "done $ASM $(date)"
