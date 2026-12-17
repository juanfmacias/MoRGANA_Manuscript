#!/bin/bash -l
#SBATCH --job-name=goss_s3val
#SBATCH --mem=128G
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --output=Logs/s3val-%j.out
#SBATCH --error=Logs/s3val-%j.err
#
# VALIDATION of the per-contig cohort roll-up (GOSSAMER db85fbc) against the canonical
# 196-haplotype result, BEFORE it is used on 464. Same invocation as run_s3.sbatch -- same
# 196 motif tables, same defaults, no declaration (the canonical table was produced by the
# derived path; the declaration was reverted 2026-09-01 and the file is byte-identical to
# the original packet output). Only difference: chunking, which must not change a row.
#
# Output goes to a hidden scratch dir that is DELETED on pass (one canonical version of
# every output -- Juan 2026-09-06) and kept only on failure, for inspection.
#
# WHAT THE INPUT SHOULD CONTAIN (ELN stage guard, re-read 2026-09-08):
#   hprc_r2_lattice/<ASM>.motifs.parquet x196 = per-haplotype motif calls on THREE
#   coordinate systems (donor, donor_self, reference); the roll-up uses the reference
#   layer only. Canonical cohort_recurrence.parquet = 2,938,044 reference loci over 196
#   assemblies, 91.21% clean, n_donors derived by name (161, the known mat/pat artefact
#   that Juan ruled to leave: "it's a donor haplotypes"). The validation output must equal
#   it row for row, including that n_donors.
#
# 128G / 8 cpu: single pass peaked at 358 GB (46180156); per-contig should sit near the
# largest chromosome's share, ~30 GB, plus polars overhead. Sized to fail loudly if the
# chunking is not actually bounding memory. seff after.
set -euo pipefail
ENV=/scratch/twlab/Juan/GOSSAMER_Data/.gossamer_env
D=/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice
V=$D/.validate_chunked
CANON=$D/cohort_recurrence.parquet
mkdir -p "$V"
echo "host $(hostname)  job ${SLURM_JOB_ID:-none}  $(date)"
echo "gossamer: $(cd /scratch/twlab/Juan/GOSSAMER && git log --oneline -1)"
echo "tables: $(ls $D/*.motifs.parquet | wc -l)"
echo

# No /usr/bin/time: the Rocky 9 compute nodes do not ship GNU time (first attempt 46708375
# died with exit 127 before the roll-up started). Wall from $SECONDS; MaxRSS from sacct on
# the batch step afterwards, which is where seff reads it anyway.
SECONDS=0
"$ENV/bin/gossamer" cohort $D/*.motifs.parquet -o "$V/cohort_recurrence.parquet" --no-tsv
echo "  roll-up wall: $((SECONDS/60)) min $((SECONDS%60)) s"
echo

"$ENV/bin/python" - "$CANON" "$V/cohort_recurrence.parquet" <<'PY'
import sys, json, polars as pl
from gossamer import cohort
canon, new = pl.read_parquet(sys.argv[1]), pl.read_parquet(sys.argv[2])
print(f"canonical {canon.height:,} rows x {canon.width} cols   chunked {new.height:,} rows x {new.width} cols")
ok = True
if canon.columns != new.columns:
    ok = False; print("!! columns differ:", set(canon.columns) ^ set(new.columns))
if canon.schema != new.schema:
    ok = False; print("!! schema differs:", {k: (canon.schema.get(k), new.schema.get(k))
                                            for k in canon.columns if canon.schema.get(k) != new.schema.get(k)})
if canon.height != new.height:
    ok = False; print("!! row counts differ")
if ok and not canon.equals(new):
    ok = False
    print("!! frames are NOT equal; first differing columns:")
    for c in canon.columns:
        a, b = canon[c], new[c]
        d = (a != b).fill_null(a.is_null() != b.is_null()).sum()
        if d:
            print(f"   {c}: {d:,} rows differ")
print("\ncanonical summarize():"); print(cohort.summarize(canon))
print("\nchunked summarize():");   print(cohort.summarize(new))
pj = sys.argv[2].replace(".parquet", ".params.json")
print("\nchunked params:", json.dumps(json.load(open(pj)), default=str)[:400])
print("\n" + ("VALIDATED: per-contig roll-up equals the canonical 196-table result, row for row."
              if ok else "FAILED: see above. Scratch output KEPT for inspection."))
sys.exit(0 if ok else 1)
PY
rc=$?
if [ $rc -eq 0 ]; then rm -rf "$V"; echo "scratch dir removed: $V"; else echo "scratch dir kept: $V"; fi
exit $rc
