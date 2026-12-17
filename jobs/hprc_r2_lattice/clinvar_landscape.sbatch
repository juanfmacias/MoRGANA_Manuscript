#!/bin/bash -l
#SBATCH --job-name=goss_fig7
#SBATCH --mem=80G
#SBATCH --cpus-per-task=4
#SBATCH --time=01:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_fig7_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_fig7_%j.out
# Figure 7 inputs: the ClinVar clinical-significance landscape in recurrence x D_ST space
# (scripts/clinvar_landscape.py). Juan's brief 2026-09-13; panel-by-panel contract in the script docstring and in
# Analysis/HPRC_r2/GOSSAMER/HPRC_r2_lattice_batches01-10.md.
# Prior art checked 2026-09-13: no `clinvar` / `landscape` entry in JuanMacias_ELN, no run_Batch_* wrapper for this
# in JuanMacias_General_Code; the shape follows this packet's own single-job analysis drivers
# (dst_clinvar_network.sbatch, dst_clinvar_omim_cases.sbatch).
# 80G/1h, from the script's own peak RSS of 55.0 GB (job 47243623). DO NOT right-size this from seff: job 47242685 COMPLETED and seff reported 6.21 GB, so it was cut to 24G
# and job 47243156 was OOM-killed at the same step -- seff samples every ~30 s and this job's peak is a spike a few
# seconds long inside a 2-minute run. The spike is the exact point-in-interval step: exploding the 1.47M dELS cCRE
# intervals to bins and joining 4.27M records against them. `/usr/bin/time -v` below records the true maximum RSS;
# right-size from THAT number, not from seff. (There is no /usr/bin/time on these nodes, so the script prints its
# own peak RSS from resource.getrusage at exit.)
#   Usage: sbatch clinvar_landscape.sbatch [--min-recurrence 24] [--q 0.05]
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)  $*"
"$ENV/bin/python" -u /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/clinvar_landscape.py "$D" "$@"
ls -la "$D/analysis/figure7" | awk 'NR>1{print $5, $9}'
