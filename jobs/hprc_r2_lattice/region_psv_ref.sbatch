#!/bin/bash -l
#SBATCH --job-name=goss_psvref
#SBATCH --mem=8G
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH -o /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvref_%j.out
#SBATCH -e /scratch/twlab/Juan/GOSSAMER_Data/Logs/goss_psvref_%j.out
# PSVs between GRCh38's two copies of a segment: A = the locus, B = its paralog copy. Extract both, align B to A
# (minimap2, long cs; preset asm5 by default), list every difference in A's coordinates.
#   $1 = out dir, $2 = A region, $3 = B region, [$4 = output file name, default psv.GRCh38_<Achr>_<Alo>_vs_<Bchr>_<Blo>.tsv],
#   [$5 = minimap2 preset, default asm5]
# IQCK (2026-09-09) wrote psv.GRCh38_chr16_vs_chr13.tsv with the name fixed here; the name and preset became
# arguments 2026-09-12 for SORD (A = SORD, B = SORD2P, same chromosome, a real pseudogene rather than a GRCh38 copy).
set -euo pipefail
SAM=/ref/twlab/software/JFMV/spack/opt/spack/linux-x86_64/samtools-1.21-ry3lvkqwj4ermg7rm7ztekulwiivpyrk/bin/samtools
MM2=/ref/twlab/software/JFMV/spack/opt/spack/linux-x86_64/minimap2-2.28-nyopptop5ngjn3summzshevic2ezocny/bin/minimap2
FA=/ref/twlab/data/Common_References/miniBWA/GRCh38/hg38.primary25.fa
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
OUT="$1"; A="$2"; B="$3"; W=$OUT/.psv_work; mkdir -p "$W"
ACHR=${A%%:*}; ALO=${A#*:}; ALO=${ALO%-*}
PRESET="${5:-asm5}"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)   A=$A  B=$B"
# samtools regions are 1-based inclusive; our regions are 0-based half-open bin coordinates
a1=$((ALO+1)); ahi=${A#*-}; b=${B#*:}; blo=${b%-*}; bhi=${B#*-}; BCHR=${B%%:*}
"$SAM" faidx "$FA" "$ACHR:$a1-$ahi" > "$W/A.fa"; "$SAM" faidx "$FA" "$BCHR:$((blo+1))-$bhi" > "$W/B.fa"
grep -v ">" "$W/A.fa" | tr -d '\n' | wc -c | xargs -I{} echo "A length {}"; grep -v ">" "$W/B.fa" | tr -d '\n' | wc -c | xargs -I{} echo "B length {}"
NAME="${4:-psv.GRCh38_${ACHR}_${ALO}_vs_${BCHR}_${blo}.tsv}"
"$MM2" -c --cs=long -x "$PRESET" -t 2 "$W/A.fa" "$W/B.fa" > "$W/B_vs_A.paf" 2> "$W/mm2.log"
echo "PAF records: $(wc -l < "$W/B_vs_A.paf")  (preset $PRESET)"; cut -f1-12 "$W/B_vs_A.paf"
"$ENV/bin/python" /scratch/twlab/Juan/Alberts_Code/Code/GOSSAMER/scripts/region_psv_ref.py "$W/B_vs_A.paf" "$ACHR" "$ALO" "$OUT/$NAME" "$BCHR" "$blo"
echo "-> $OUT/$NAME  ($(($(wc -l < "$OUT/$NAME") - 1)) differences)"
cp "$W/B_vs_A.paf" "$OUT/${NAME%.tsv}.paf"     # the alignment itself (the aligned pieces, in A and B coordinates) is part of the record
echo "-> $OUT/${NAME%.tsv}.paf"
rm -rf "$W"
