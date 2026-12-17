"""Propagate a coarse per-bin table onto a finer grid: each fine bin inherits the coarse bin that contains it.

Juan, 2026-09-18: "for special cases like this one, I would like to do propogation of information in a way. Like
copying the Dst infromation from the 1kb intervals to teh 250bp intervals".

The case for it: D_ST needs the 456-haplotype cohort and the cohort is at 1 kb, so a 250 bp view of one haplotype
cannot have measured differentiation. Inheriting it is honest as long as nobody can later mistake an inherited
value for a measured one -- so every output row carries `source_bin_size` and `propagated`, and the file name says
it too. **A propagated value is a statement about the parent kilobase, repeated on each of its children.**

COUNTS ARE THE TRAP AND ARE NOT RESCALED. A count column on a 1 kb bin (n_hap, n_distorted, a dbSNP total) becomes
the PARENT's count on each child, so summing a propagated count over fine bins multiplies it by the fan-out. Rates,
fractions and D_ST itself propagate cleanly because they are intensive. Column names are left untouched rather
than renamed, because renaming them would break the pattern Argos matches on; the flag columns are the guard.

The fan-out must be exact: coarse_bin % fine_bin == 0. Children that fall past the end of a chromosome are
dropped when a `.fai` is given, so the file never claims bins the sequence does not have.

EMITS <out.parquet>: the same columns, one row per fine bin, plus `source_bin_size` (Int64) and `propagated` (Bool).

Usage: propagate_bins.py <src.parquet> <coarse_bin> <fine_bin> <out.parquet>
                         [--key contig,start] [--fai <ref.fa.fai>]
"""
import os
import resource
import sys

import polars as pl

SRC, COARSE, FINE, OUT = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
KEY = (sys.argv[sys.argv.index("--key") + 1] if "--key" in sys.argv else "contig,start").split(",")
FAI = sys.argv[sys.argv.index("--fai") + 1] if "--fai" in sys.argv else None
CHROM, START = KEY
if COARSE % FINE:
    sys.exit(f"coarse bin {COARSE} is not a multiple of fine bin {FINE}: the fan-out would not be exact")
N = COARSE // FINE

src = pl.read_parquet(SRC)
if START not in src.columns or CHROM not in src.columns:
    sys.exit(f"{SRC} has no ({CHROM}, {START}) key; columns are {src.columns}")
# DEFINITIONAL ROWS HAVE NO COORDINATES. pCLAI's per-sample tables carry ~45 k rows with null contig/start -- they
# describe the assembly, not a locus. They cannot be placed on any grid, so they are dropped here rather than
# silently fanned out into four null-keyed rows apiece.
n_null = src.filter(pl.col(CHROM).is_null() | pl.col(START).is_null()).height
if n_null:
    src = src.filter(pl.col(CHROM).is_not_null() & pl.col(START).is_not_null())
    print(f"  dropped {n_null:,} rows with no coordinates (definitional bins)", flush=True)
bad = src.filter(pl.col(START) % COARSE != 0).height
if bad:
    sys.exit(f"{bad:,} rows have a {START} that is not a multiple of {COARSE}: this table is not on that grid")
print(f"{SRC}\n  {src.height:,} rows x {src.width} cols at {COARSE} bp -> fan-out {N}", flush=True)

# pl.int_ranges over two scalars yields ONE row, not one per source row; build the child offsets as a literal
# list and explode that instead, so each parent fans out to exactly N children.
out = (src.with_columns(pl.lit(list(range(N)), dtype=pl.List(pl.Int64)).alias("_child")).explode("_child")
          .with_columns((pl.col(START) + pl.col("_child") * FINE).alias(START))
          .drop("_child")
          .with_columns(pl.lit(COARSE, dtype=pl.Int64).alias("source_bin_size"),
                        pl.lit(True).alias("propagated")))

if FAI:
    lens = (pl.read_csv(FAI, separator="\t", has_header=False, columns=[0, 1],
                        new_columns=[CHROM, "_len"]).with_columns(pl.col("_len").cast(pl.Int64)))
    before = out.height
    out = out.join(lens, on=CHROM, how="inner").filter(pl.col(START) < pl.col("_len")).drop("_len")
    print(f"  clipped to sequence ends via {os.path.basename(FAI)}: {before:,} -> {out.height:,} rows", flush=True)

out = out.sort([CHROM, START])
out.write_parquet(OUT, compression="zstd")
print(f"-> {OUT}  {out.height:,} rows x {out.width} cols  {os.path.getsize(OUT) / 1e9:.2f} GB", flush=True)
print(f"   expected {src.height * N:,} before clipping; every value is the parent {COARSE} bp bin's, repeated "
      f"{N}x, and COUNT columns were NOT rescaled", flush=True)
print(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GiB")
