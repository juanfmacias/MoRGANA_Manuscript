#!/bin/bash -l
#SBATCH --job-name=goss_gimp
#SBATCH --mem=80G
#SBATCH --cpus-per-task=4
#SBATCH --time=03:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gimp_%A_%a.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_gimp_%A_%a.out
# The improvement_on_reference bundle aggregated to genes, one array task per haplotype, for the hprc_r2_lattice packet
# (Juan via FATA, 2026-09-13: Figure 5 rescue PCAs need the gene x haplotype improvement matrix for all 464).
# Same step as scripts/packet/gene_improve_only.sbatch (the backfill driver that produced lattice_cohort_hprc's 22
# tables), which reads the manifest with `read ASM ROOT` and would put "root<TAB>batch" into ROOT on the 3-column HPRC
# manifests -- hence this copy with the third field consumed.
# RESOURCES, and why they are not the validate-one's: HG002_mat alone took 5:59 / 51.45 GB, and I set 64G / 30 min from
# that. Under the real array (12 concurrent) the typical task took ~10 min at 52-61 GB and 81 of the 268 blew the 30 min
# wall (0 of 196 did). One fast haplotype run alone is not a time estimate for a throttled array. 80G / 3 h: memory back
# to the recorded stage-2 envelope (the observed peak was 90% of 64 GB), wall well clear of contention.
#   sbatch --array=1-N%16 gene_improvement.sbatch <manifest.tsv>      -> hprc_r2_lattice/analysis/<asm>.gene_improvement.tsv
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
MANIFEST="$1"
IFS=$'\t' read -r ASM ROOT _ < <( sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST" )
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  task ${SLURM_ARRAY_TASK_ID}  $(date)   $ASM  $ROOT"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/gene_improvement.py "$ASM" "$ROOT" "$D/analysis"
ls -la "$D/analysis/$ASM.gene_improvement.tsv" | awk '{print $5, $9}'
