#!/bin/bash -l
#SBATCH --job-name=goss_rrscore
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:20:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_rrscore_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_rrscore_%j.out
# GOSSAMER side of MoRGANA's region_reads re-simulation (scripts/region_reads_score.py): at the gene's P/LP positions,
# where did the production mates whose origin covers the position land? Juan, 2026-09-12 (SORD). The MoRGANA side
# (MoRGANA_Data/Standardized_Workflows_Dev/region_reads: select_donor_regions.py, lattice_simulate_region.py,
# S_region_align*.sbatch) produced RegionReads_SORD_chr15/<hap>/phase*/landings.tsv.gz; nothing is re-simulated here.
#   Usage: sbatch region_reads_score.sbatch <region_reads_dir> <assembly[,assembly...]> <GENE> <tag> <locus> <paralog> [--rollup]
#   Output: GOSSAMER_Data/hprc_r2_lattice/analysis/region/<tag>/region_reads/   (the BAMs and landings stay on MoRGANA's ground)
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
RR="$1"; ASMS="$2"; GENE="$3"; TAG="$4"; LOCUS="$5"; PARALOG="$6"; shift 6
OUT=$D/analysis/region/$TAG/region_reads
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   $RR  $ASMS  $GENE  $TAG  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_reads_score.py "$RR" "$ASMS" "$D/analysis/clinvar/network/genes/$GENE.records.tsv" "$OUT" \
    --tag "$TAG" --locus "$LOCUS" --paralog "$PARALOG" --tiers PLP "$@"
ls -la "$OUT" | awk 'NR>1{print $5, $9}' | tail -15
