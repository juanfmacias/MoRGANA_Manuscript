#!/bin/bash -l
#SBATCH --job-name=goss_vcfeval
#SBATCH --mem=24G
#SBATCH --cpus-per-task=8
#SBATCH --time=00:45:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfeval_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_vcfeval_%j.out
# HG002 short-read callset vs GIAB v5.0q small-variant truth, rtg vcfeval (Juan, 2026-09-12: "run vcf
# eval on them, so that we can then compare TP, FP, FN rate per interval vs distortion stuff").
# LOCATION (Juan, 2026-09-12): the rtg run, the indexed callset and the SDF are MoRGANA-side artefacts and live
# under MoRGANA_Data (Benchmarking_Samples/HG002_vcfeval, ReferenceGenomes/hg38.sdf); only the GOSSAMER join
# tables (per-bin table, analysis/, variants/) live under GOSSAMER_Data/hg002/vcfeval.
#   calls : /ref/twlab/data/Common_References/HG002_hiseqx_callset/HG002.hiseqx.pcr-free.40x.deepvariant-v1.0.grch38.vcf.gz
#           DeepVariant 1.0.0, HiSeqX PCR-free 40x, GRCh38. Header declares 3,366 contigs (the 455 hg38
#           names with lengths identical to /scratch/twlab/genome/hg38/hg38.fa, plus 2,385 decoy, 525 HLA
#           and chrEBV: the GRCh38_full_analysis_set_plus_decoy_hla signature); RECORDS sit on chr1-22, X, Y
#           and chrM only (7,285,084 = 4,822,483 PASS + 2,462,601 RefCall; LowQual declared, unused), so
#           vcfeval warnings naming decoy/HLA header sequences absent from the SDF are expected and inert.
#           No index ships and the directory is shared, so the VCF is symlinked into MoRGANA_Data and
#           indexed beside the symlink; md5 pinned below (the file ships no checksum).
#   truth : /ref/twlab/data/Common_References/HG002_NA24385_son_v5.0q/HG002_GRCh38_v5.0q_smvar.{vcf.gz,vcf.gz.tbi,benchmark.bed}
#           GIAB v5.0q (T2T-Q100 v1.1 assembly-based), GRCh38, chr1-22/X/Y; verified against the shipped
#           checksum.md5 here. stvar is an SV benchmark (truvari), not applicable to a DV callset.
#   SDF   : MoRGANA_Data/ReferenceGenomes/hg38.sdf from /scratch/twlab/genome/hg38/hg38.fa (the project's GRCh38, the
#           reference the transport-graph bins live on; its md5 is logged the one time the SDF is built).
# Invocation. Lab precedent (johnegarza MPRC/DV-vcfeval, 24 vcfeval.log files, May 2026, RTG 3.12):
# `rtg vcfeval -T N -b truth -c calls -o out -t SDF`, defaults otherwise (score field GQ, PASS records only
# in both files, genotype-level match, split tp/fp/fn/tp-baseline). Here: the same, plus
#   -e <benchmark.bed>  a GIAB benchmark is defined only inside its confident regions (GA4GH best practice);
#   --ref-overlap       what GIAB's recommended path (hap.py --engine vcfeval) always passes; without it a
#                       small fraction of overlapping representations in repeat/complex loci, exactly the
#                       loci GOSSAMER flags, would be scored FP+FN instead of TP. --decompose is NOT used
#                       (it splits records and would break the per-record bin join).
# Records outside the BED (all chrM, chrY PAR, ...), inside "too complex" windows, or skipped at load are in
# NONE of the four split VCFs: the post-run block counts them from vcfeval.log so the later per-bin join
# does not read absence as "no variant". summary.txt: cite the "None" row (all PASS records); the other
# row is the max-F GQ threshold.
# Tool: GOSSAMER_Data/.rtg_env (conda: rtg-tools 3.13 hdfd78af_0 + openjdk 25.0.2; lock file
# Alberts_Code/Code/GOSSAMER/envs/rtg_env.explicit.txt; RTG_TALKBACK=false set in its rtg.cfg). The rtg
# wrapper ignores an exported RTG_MEM and honours only a leading `RTG_MEM=NNG` argument, and picks up any
# inherited JAVA_HOME, so both are set explicitly below.
# Re-run rule: an existing complete output is left alone (exit 3); a partial output from a failed run must be
# inspected (vcfeval.log) and removed by hand before re-running. The SDF is built to a .building name and
# moved into place only on success; the calls index is always rebuilt (seconds).
set -euo pipefail
ENVDIR=/scratch/twlab/Juan/GOSSAMER_Data/.rtg_env
RTG=$ENVDIR/bin/rtg
export JAVA_HOME=$ENVDIR/lib/jvm
FA=/scratch/twlab/genome/hg38/hg38.fa
SDF=/scratch/twlab/Juan/MoRGANA_Data/ReferenceGenomes/hg38.sdf
CALLS_SRC=/ref/twlab/data/Common_References/HG002_hiseqx_callset/HG002.hiseqx.pcr-free.40x.deepvariant-v1.0.grch38.vcf.gz
CALLS_MD5=242ff557749ee0e3f4014a96d8e49d73
T=/ref/twlab/data/Common_References/HG002_NA24385_son_v5.0q
TRUTH=$T/HG002_GRCh38_v5.0q_smvar.vcf.gz
BED=$T/HG002_GRCh38_v5.0q_smvar.benchmark.bed
D=/scratch/twlab/Juan/MoRGANA_Data/Benchmarking_Samples/HG002_vcfeval
CALLS=$D/calls/$(basename "$CALLS_SRC")
OUT=$D/hiseqx_dv1.0_vs_v5.0q_smvar
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
if [ -d "$OUT" ]; then
  if [ -s "$OUT/summary.txt" ]; then echo "$OUT already holds a complete run; nothing to do"; else
    echo "$OUT holds PARTIAL output from a failed run: inspect $OUT/vcfeval.log, then rm -r it to re-run"; fi
  exit 3
fi
mkdir -p "$D/calls"; cd "$D"
"$RTG" version
echo "== input checksums"
(cd "$T" && grep -E ' HG002_GRCh38_v5.0q_smvar\.(vcf\.gz|vcf\.gz\.tbi|benchmark\.bed)$' checksum.md5 | md5sum -c -)
echo "$CALLS_MD5  $CALLS_SRC" | md5sum -c -
if [ ! -d "$SDF" ]; then
  echo "== rtg format: $FA -> $SDF"; md5sum "$FA" "$FA.fai"; SECONDS=0
  rm -rf "$SDF.building"
  "$RTG" RTG_MEM=8G format -o "$SDF.building" "$FA" && mv "$SDF.building" "$SDF"
  echo "   sdf built in ${SECONDS}s"
fi
"$RTG" sdfstats "$SDF"
ln -sfn "$CALLS_SRC" "$CALLS"
echo "== rtg index (calls)"; rm -f "$CALLS.tbi"; "$RTG" index -f vcf "$CALLS"
echo "== rtg vcfeval"; SECONDS=0
"$RTG" RTG_MEM=20G vcfeval -T "${SLURM_CPUS_PER_TASK:-8}" -b "$TRUTH" -c "$CALLS" -e "$BED" -t "$SDF" --ref-overlap -o "$OUT"
echo "   vcfeval done in ${SECONDS}s"
echo "== summary.txt"; cat "$OUT/summary.txt"
echo "== outputs"; ls -la "$OUT" | awk 'NR>1{print $5, $9}'
for f in tp fp fn tp-baseline; do echo "$f records: $(zcat "$OUT/$f.vcf.gz" | grep -vc '^#' || true)"; done
echo "== vcfeval.log: dropped-record signals"
echo "too-complex windows: $(grep -c 'too complex' "$OUT/vcfeval.log" || true)"
grep -i -E 'skipped|problematic|outside|not found in|warning' "$OUT/vcfeval.log" | grep -v -i "HLA-\|_decoy" | head -20 || true
echo "warnings naming decoy/HLA header sequences: $(grep -c -E 'HLA-|_decoy' "$OUT/vcfeval.log" || true)"
echo "== Common_References untouched?"; ls -la "$(dirname "$CALLS_SRC")"
