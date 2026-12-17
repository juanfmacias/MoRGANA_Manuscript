#!/bin/bash -l
#SBATCH --job-name=goss_binann
#SBATCH --mem=48G
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_binann_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_binann_%j.out
# Rebuild the compute-once GRCh38 1 kb bin annotation table (refs/GRCh38_bin_annotations.1kb),
# project-agnostic: every project joins to it. The script recomputes the 25 original columns, compares
# them exactly against the table on disk, keeps that table as the base and appends only new columns
# (exit 2 and a hidden staging file on any difference beyond RepeatMasker exact-bp ties).
# Previous build: job 44659847, 2026-08-08, 3 m 59 s, 4.4 GB peak (submitted by --wrap from the hllab
# tree; this driver replaces that). 2026-09-11: adds gene_part_bt + biotype flags (Juan: coding vs
# non-coding exons). 12G = 2.7x the measured peak; the biotype frames and the tie check add a few
# hundred MB. The GTF md5 is CHECKED against the value pinned in the script (the file was rewritten on
# disk on 2026-09-07); the other rebuilt inputs are fingerprinted for the record.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
S=/scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts
G=/scratch/twlab/genome/hg38
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo "e2706bb455cc69577644b4fcb56e3821  $G/gencode.v37.basic.annotation.gtf" | md5sum -c -
md5sum $G/rmsk/rmsk_no_contig.txt $G/hg38.fa.fai /scratch/twlab/Juan/GOSSAMER_Data/refs/cpgIslandExt.hg38.sorted.bed.gz
# Args pass through: --bin-size 250 builds the same annotations on a 250 bp grid into its own file, which Argos
# needs when browsing a graph binned at that size. With no args this is the canonical 1 kb rebuild and the
# append-only gate applies; a non-default bin size has no table to compare against, so the gate does not fire.
rc=0; "$ENV/bin/python" -u "$S/bin_annotation_table.py" "$@" || rc=$?
ls -la /scratch/twlab/Juan/GOSSAMER_Data/refs/ | grep -i "bin_annotations"
echo "builder exit code $rc"; exit $rc
