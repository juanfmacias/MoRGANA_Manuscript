#!/bin/bash -l
#SBATCH --job-name=goss_sync
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --time=03:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sync_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_sync_%j.out
# Per-interval syncmer sidecar for a transport graph (scripts/interval_syncmers.py). Juan, 2026-09-15: sequence
# content attached to the graph's nodes, so an observed transport edge can be read against what the two intervals
# actually share. NOT part of the standard packet — built per graph, on demand.
#
# Prior art checked 2026-09-15: no syncmer or minimizer work of ours in JuanMacias_ELN or JuanMacias_General_Code
# (the only hits are external tools — locityper's -m k,w and a minigraph install note), and nothing in GOSSAMER
# src/ or the project toolchain. The driver shape follows drivers/root/bin_annotation_table.sbatch, the other
# refs-building single job.
#
# WHERE OUTPUT GOES. The reference side is assembly-independent — every graph aligned to hg38.primary25 shares it —
# so it lives in refs/ and is built once. The donor side is per assembly and lives with THE PACKET WHOSE WORK IT
# SERVES -- not with the donor (Juan, 2026-09-15: the HG002 lattice sidecar is hprc_r2_lattice work, not hg002).
#
# 48G/3h, sized from the chr8 validate-one (7.9 GB at 147 Mb, jobs 47386707/08): the peak is one chromosome's worth of uint64 arrays (chr1 at 244 Mb needs roughly a dozen of them) plus
# the global np.unique over every selected hash. Right-size from the script's own printed peak RSS, never from
# seff -- seff samples every ~30 s and has already missed a 55 GB spike on a short job in this packet.
#   Usage: sbatch interval_syncmers.sbatch <fasta> <out.parquet> --space REF|<assembly> [--chrom chr8] \
#                                          [--k 21] [--s 11] [--bin-size 1000 500 ...]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/interval_syncmers.py "$@"
