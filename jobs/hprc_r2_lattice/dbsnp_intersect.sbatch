#!/bin/bash -l
#SBATCH --job-name=goss_dbsnpx
#SBATCH --mem=4G
#SBATCH --cpus-per-task=4
#SBATCH --time=00:10:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dbsnpx_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_dbsnpx_%j.out
# dbSNP b154 per-bin density (from dbsnp_bin_counts.sbatch) x D_ST significance, both quantities, five
# metrics: significance by density decile, plus the refs table in columnar form. Submit with
# --dependency=afterok:<counts job>. Juan, 2026-09-10. Record check (JuanMacias_ELN, General_Code): no
# prior dbSNP binning step exists, this is the first version. 24G: one D_ST table (~2.74M rows) + its
# null + the 3.1M-row density table at a time. Measured (job 46928422): 12 s, 1.33 GB -> 4G / 10 min.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
R=/scratch/twlab/Juan/GOSSAMER_Data/refs
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
IN="$R/dbsnp_b154_bins.1kb.parquet"; [ -s "$IN" ] || IN="$R/dbsnp_b154_bins.1kb.tsv"; test -s "$IN"   # TSV only right after the counts job; it is converted and removed
"$ENV/bin/python" -u "$S/dbsnp_intersect.py" "$IN" "$D/analysis" "$D/analysis/null/explore/dbsnp" "$R" --q 0.05
ls -la "$D/analysis/null/explore/dbsnp" | tail -n +2 | awk '{print $5, $9}'
