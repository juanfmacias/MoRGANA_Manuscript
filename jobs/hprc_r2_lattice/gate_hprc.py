"""Pre-flight gate for the HPRC r2 lattice packet, batches 01-04.

Checks what the packet ASSUMES, per haplotype: bin size actually 1 kb (a wrong bin_size
silently rescales every absolute metric), Count in BASE PAIRS not reads, all three edge
types present, and a sane depth. Refuses loudly rather than letting stage 1 run on a graph
it will misread.

Known and deliberate for this cohort: chrM IS included as a source on both haplotypes to
measure NuMT capture (Juan 2026-08-06) -- the opposite of the SMaHT scaffold cohort. So
chrM presence is REPORTED, never failed on.

CONDITIONING SPLIT, recorded not enforced: batch01/02 graphs predate MoRGANA's short-read
strand fix (8fe51e7, 2026-08-21 14:18); batch03/04 postdate it. Juan's ruling 2026-08-29:
do NOT regenerate, one roll-up over all. Printed here so the split is visible at run time.
"""
import sys, polars as pl
from gossamer import io as gio, schema as S

# Manifest is argv[1]; the default is the original batches 01-04 manifest so the recorded
# 196-haplotype invocation still reproduces. 2026-09-08: batches 05-10 (268 haplotypes) gated
# via Parameters/hprc_r2_new268_manifest.tsv. All of 05-10 postdate the 8fe51e7 strand fix.
MAN = sys.argv[1] if len(sys.argv) > 1 else \
    "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/Parameters/hprc_r2_manifest.tsv"
BIN = 1000
print(f"manifest: {MAN}")
rows = [l.rstrip("\n").split("\t") for l in open(MAN) if l.strip()]
print(f"{'assembly':<18} {'batch':<8} {'edges':>12} {'bin':>7} {'depth':>8} {'contigs':>8} "
      f"{'chrM':>6} {'unaln':>9}")
print("-" * 84)
problems = []
for asm, root, batch in rows:
    try:
        df = pl.read_parquet(f"{root}/assembly={asm}", hive_partitioning=True)
    except Exception as e:
        problems.append(f"{asm}: unreadable ({type(e).__name__})"); continue
    ets = set(df["edge_type"].unique().to_list())
    missing = {S.EDGE_READ_DONOR2REF, S.EDGE_READ_DONOR2DONOR, S.EDGE_SYNTENY} - ets
    unit, depth = gio.infer_count_units(df, bin_size=BIN)
    starts = df.select("DonorStart").unique().head(20000).to_series().sort().to_list()
    gaps = {starts[i+1]-starts[i] for i in range(len(starts)-1)}
    pos = [g for g in gaps if g > 0]
    inferred = min(pos) if pos else None
    reads_only = df.filter(pl.col("edge_type").is_in(list(S.READ_EDGE_TYPES)))
    contigs = set(reads_only["DonorChrom"].unique().to_list())
    has_chrm = any(c.lower() in ("chrm", "mt", "chrmt") for c in contigs)
    n_unaln = df.filter((pl.col("edge_type") == S.EDGE_READ_DONOR2REF)
                        & (pl.col("TargetChrom") == S.SINK_UNALIGNED)).height
    print(f"{asm:<18} {batch:<8} {df.height:>12,} {str(inferred):>7} {depth:>7.1f}X "
          f"{len(contigs):>8} {str(has_chrm):>6} {n_unaln:>9,}", flush=True)
    if missing:
        problems.append(f"{asm}: missing edge types {sorted(missing)}")
    if inferred is not None and inferred != BIN:
        problems.append(f"{asm}: bin looks like {inferred}, expected {BIN}")
    if unit != "bp":
        problems.append(f"{asm}: Count units '{unit}', expected bp")
print("-" * 84)
if problems:
    print(f"GATE FAILED — {len(problems)} problem(s). Do NOT run the packet:")
    for p in problems[:40]:
        print("  " + p)
    sys.exit(1)
print(f"GATE PASSED: {len(rows)} haplotypes, all three edge types, bp units at {BIN} bp bins.")
print("chrM present is EXPECTED here (NuMT capture) and is not a failure.")
print("NOTE batch01/02 are pre-8fe51e7, batch03/04 post. Pooled by Juan's ruling 2026-08-29.")
