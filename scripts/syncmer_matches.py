"""Shared syncmers between two intervals — the dotplot, and the acceptance check for the sidecar.

A row of `interval_syncmers.py`'s output attaches syncmers to a graph node. This turns two sets of those rows into
MATCHES: every pair of anchors with the same hash, one from each side, with the coordinate pair a dotplot plots and
the strand relation that says which way the diagonal runs.

    dot = (pos_A, pos_B, rc_A XOR rc_B)      rc_xor False -> forward diagonal, True -> inverted (anti-diagonal)

`--max-mult` is the control that makes a plot readable: a high-copy anchor (an Alu 21-mer at 6,000 copies) matches
everything and turns a window into a black square. The multiplicity is stored per anchor precisely so this filter
costs nothing.

WHY THIS IS THE ACCEPTANCE CHECK. The whole reason the sidecar selects on the CANONICAL k-mer is that an inverted
paralog must select the same sites as its parent. SORD (chr15:45,023,146-45,077,185, +) and SORD2P
(chr15:44,825,747-44,884,694, -) are a known minus-strand paralog pair at 0.885-0.994 identity across 8 blocks.
If the design is right, matching those two regions yields a dense ANTI-diagonal; if selection were forward-only, or
the rc flag were wrong, it would yield almost nothing. That is a property of the file, testable without a renderer.

EMITS a TSV of matches (pos_a, pos_b, rc_xor, mult_a, mult_b) and, on stdout, the counts a caption would need:
matched anchors, how many are inverted, and the span each side covers.

Usage: syncmer_matches.py <syncmers.parquet> <chromA:startA-endA> <chromB:startB-endB> <out.tsv>
                          [--max-mult 20] [--space REF] [--b-parquet <other.parquet> --b-space HG002_mat]
       Two parquets + two spaces compares a donor interval against a reference interval. The coordinates are read
       in each file's OWN space, which is the only way these may be crossed: through matched sequence, never by
       assuming a donor coordinate means anything in GRCh38.
"""
import os
import sys

import polars as pl

A = sys.argv[1:]
if len(A) < 4:
    sys.exit(__doc__)
PARQ, REG_A, REG_B, OUT = A[0], A[1], A[2], A[3]


def opt(name, default=None, cast=str):
    return cast(A[A.index(name) + 1]) if name in A else default


MAXM = opt("--max-mult", 20, int)
SPACE_A = opt("--space")
PARQ_B = opt("--b-parquet", PARQ)
SPACE_B = opt("--b-space", SPACE_A)


def parse(r):
    c, _, rest = r.partition(":")
    s, _, e = rest.partition("-")
    return c, int(s.replace(",", "")), int(e.replace(",", ""))


def anchors(path, region, space, bin_size=None):
    """Anchors of one interval, as absolute positions. Bin-level predicate first, then exact by position."""
    chrom, start, end = parse(region)
    q = pl.scan_parquet(path).filter(pl.col("chrom") == chrom)
    if space:
        q = q.filter(pl.col("space") == space)
    b = q.select("bin_size").first().collect()["bin_size"][0] if bin_size is None else bin_size
    df = (q.filter((pl.col("bin_start") >= (start // b) * b) & (pl.col("bin_start") <= end))
           .select("bin_start", "syncmer_off", "syncmer_hash", "syncmer_rc", "syncmer_mult")
           .collect()
           .explode("syncmer_off", "syncmer_hash", "syncmer_rc", "syncmer_mult")
           .with_columns((pl.col("bin_start") + pl.col("syncmer_off")).alias("pos"))
           .filter((pl.col("pos") >= start) & (pl.col("pos") < end)))
    return df.select("pos", "syncmer_hash", "syncmer_rc", "syncmer_mult"), b


a, binA = anchors(PARQ, REG_A, SPACE_A)
b, binB = anchors(PARQ_B, REG_B, SPACE_B)
print(f"A {REG_A}  {a.height:,} anchors (bin {binA})\nB {REG_B}  {b.height:,} anchors (bin {binB})", flush=True)

keep = (pl.col("syncmer_mult") <= MAXM)
m = (a.filter(keep).rename({"pos": "pos_a", "syncmer_rc": "rc_a", "syncmer_mult": "mult_a"})
      .join(b.filter(keep).rename({"pos": "pos_b", "syncmer_rc": "rc_b", "syncmer_mult": "mult_b"}),
            on="syncmer_hash", how="inner")
      .with_columns((pl.col("rc_a") ^ pl.col("rc_b")).alias("rc_xor"))
      .select("pos_a", "pos_b", "rc_xor", "mult_a", "mult_b", "syncmer_hash")
      .sort("pos_a", "pos_b"))
m.write_csv(OUT, separator="\t")

n_inv = int(m["rc_xor"].sum())
print(f"-> {OUT}  {m.height:,} matched anchor pairs at mult <= {MAXM}\n"
      f"   inverted (anti-diagonal) {n_inv:,} of {m.height:,}"
      + (f" = {n_inv / m.height:.3f}" if m.height else "")
      + (f"\n   A span covered {int(m['pos_a'].min()):,}-{int(m['pos_a'].max()):,}"
         f"   B span covered {int(m['pos_b'].min()):,}-{int(m['pos_b'].max()):,}" if m.height else ""),
      flush=True)
if m.height:
    # A real paralogy shows up as matches concentrated on a line; scattered noise does not. Report the spread of
    # (pos_a +/- pos_b), whose narrowness IS the diagonal, without fitting anything.
    d = m.with_columns((pl.col("pos_a") + pl.col("pos_b")).alias("anti"), (pl.col("pos_a") - pl.col("pos_b")).alias("fwd"))
    for lab, col, sub in (("anti-diagonal", "anti", d.filter(pl.col("rc_xor"))),
                          ("forward diagonal", "fwd", d.filter(~pl.col("rc_xor")))):
        if sub.height:
            q10, q90 = sub[col].quantile(0.1), sub[col].quantile(0.9)
            print(f"   {lab}: n={sub.height:,}  offset median {sub[col].median():,.0f}  q10-q90 spread "
                  f"{q90 - q10:,.0f} bp", flush=True)
