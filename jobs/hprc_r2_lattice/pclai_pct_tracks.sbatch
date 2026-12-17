#!/bin/bash -l
#SBATCH --job-name=goss_pcttrk
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_pcttrk_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_pcttrk_%j.out
# Per-pCLAI-cluster %distorted / %strong browser tracks over the D_ST cohort (Juan, 2026-09-09).
#
# WHAT THE INPUT CONTAINS: pclai/*.pclai_metrics.parquet, one row per (haplotype, GRCh38 1 kb
# autosomal bin) with the haplotype's LOCAL ancestry cluster (pCLAI window centroid) and the two
# motif indicators is_distorted (motif != simple) / is_strong (strong or structural_relocation
# family) -- 456 haplotypes, ~1.22e9 rows, the same files the D_ST tables came from.
# WHAT COMES OUT: per (interval, cluster) with >= 3 haplotypes: n_hap, n_distorted, n_strong and
# the two fractions (analysis/cohort.pct_by_cluster.parquet + .params.json with the cluster ->
# label map), and 2 x 4 bigWigs cohort.pct_{distorted,strong}.<label>.bw in browser_tracks/.
# Expect ~2.74M intervals (the ancestry-called key union is 2,744,153) and 4 clusters.
#
# 64G: the roll-up is per contig like stage B, whose peak was 29-35 GB on the same rows.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
FAI=/ref/twlab/data/Common_References/miniBWA/GRCh38/hg38.primary25.fa.fai
KENT=/ref/twlab/software/spack/opt/spack/linux-rocky8-x86_64/gcc-8.5.0/kentutils-302.1-sg6nka2qrenrq2xgbn2ax5hzrkbam5hf/bin
[ -x "$KENT/wigToBigWig" ] || { echo "ERROR: wigToBigWig not at $KENT" >&2; exit 1; }
TRACKS=$D/browser_tracks; SIZES=$TRACKS/GRCh38.chrom.sizes
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
SECONDS=0
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_pct_by_cluster.py \
    "$D/pclai" "$D/analysis/cohort.pct_by_cluster" --min-group 3
echo "roll-up: $((SECONDS/60))m$((SECONDS%60))s"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/pclai_pct_tracks.py \
    "$D/analysis/cohort.pct_by_cluster.parquet" "$TRACKS" "$FAI"
[ -s "$SIZES" ] || cut -f1,2 "$FAI" > "$SIZES"
for BG in "$TRACKS"/cohort.pct_*.bedGraph; do
    [ -s "$BG" ] || continue
    LC_ALL=C sort -k1,1 -k2,2n "$BG" -o "$BG"
    "$KENT/wigToBigWig" "$BG" "$SIZES" "${BG%.bedGraph}.bw" && rm -f "$BG"
    echo "  -> $(basename "${BG%.bedGraph}.bw")  $(du -h "${BG%.bedGraph}.bw" | cut -f1)"
done
ls -la --time-style=long-iso "$TRACKS"/cohort.pct_* | awk '{print $5, $6, $7, $8}'
echo "done $(date)  total $((SECONDS/60))m$((SECONDS%60))s"
