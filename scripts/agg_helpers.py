"""Maximal runs of qualifying bins -- the clustering of a filtered bin set, counted on the set itself.

WHAT THIS REPLACES, AND WHY (Juan, 2026-09-20: "replace with n_runs").

Every ClinVar-network table used to report `n_regions`, which counted how many UNIVERSE REGIONS were TOUCHED by
at least one qualifying bin. A universe region is a maximal run of adjacent bins carrying >= 1 non-simple
haplotype, assigned once in dst_clinvar_network.py BEFORE any view filter is applied. That number answered
nobody's question:

  - two qualifying bins 500 kb apart inside one long universe region counted as ONE
  - two ADJACENT qualifying bins straddling a universe gap counted as TWO
  - the universe regions themselves run from a single 1 kb bin to 4.77 Mb (median 1 bin, 33,280 of 55,728 are
    a single bin), so the unit has no characteristic size to reason about

FATA read the column as runs of qualifying bins -- which is what the name implies, and the only thing anyone
wanted it for: are these N bins scattered single kb, or a few hundred blocks? Nothing downstream consumed the
old number, so it is replaced rather than renamed.

Reported at several gap tolerances on purpose. A strict run is brittle -- one non-qualifying bin splits it --
and committing to a single merge distance would bury that sensitivity in a chosen threshold. `gap` is in BINS:
0 = strictly adjacent, 1 = tolerate one missing bin, and so on.

NOT the row count of a view's regions.tsv, which is a different granularity again (universe regions that carry
both a qualifying bin and a non-benign ClinVar record). The two differ several-fold and both names are reported
so they cannot be silently conflated.
"""
BIN = 1000
GAPS = (0, 1, 10)
KEY = ["contig", "bin_start"]


def col(gap):
    """Column name for a gap tolerance; gap 0 is the bare `n_runs` so the default reads plainly."""
    return "n_runs" if gap == 0 else f"n_runs_gap{gap}"


def n_runs(bins, gaps=GAPS, key=KEY, bin_size=BIN):
    """Count maximal runs of the bins in `bins`, one entry per gap tolerance.

    `bins` is any frame carrying the key columns; duplicates are collapsed first, so passing a variant-level
    table rather than a bin-level one gives the same answer.
    """
    if bins.height == 0:
        return {col(g): 0 for g in gaps}
    d = bins.select(key).unique().sort(key)
    contig, start = d[key[0]].to_list(), d[key[1]].to_list()
    out = {}
    for g in gaps:
        n, lim = 1, bin_size * (g + 1)
        for i in range(1, len(start)):
            if contig[i] != contig[i - 1] or start[i] - start[i - 1] > lim:
                n += 1
        out[col(g)] = n
    return out


def runs_by_group(df, group, gap=0, key=KEY, bin_size=BIN, name="n_runs"):
    """Per-group run count as a small frame to join back on `group`.

    The vectorised counterpart of n_runs(), for tables that hold many groups at once (per gene, per cCRE). A
    Python loop cannot run inside a polars group_by().agg(), and the break condition has to include the group
    boundary itself or the last bin of one group chains onto the first of the next.

    Bins are de-duplicated first: callers usually pass a VARIANT-level table, where one bin appears once per
    record it carries, and counting those as separate bins would inflate every run count.
    """
    import polars as pl
    lim = bin_size * (gap + 1)
    brk = ((pl.col(group) != pl.col(group).shift(1))
           | (pl.col(key[0]) != pl.col(key[0]).shift(1))
           | (pl.col(key[1]) - pl.col(key[1]).shift(1) > lim)).fill_null(True)
    return (df.select(group, *key).unique().sort([group, *key])
              .with_columns(brk.alias("_brk")).group_by(group).agg(pl.col("_brk").sum().alias(name)))


def modal(col, alias=None, tie_alias=None, with_tie=True):
    """Deterministic modal value of `col` within a group, plus how wide the tie was.

    `pl.col(x).mode()` returns tied modal values in UNSPECIFIED order, so `.mode().first()` is a coin flip
    whenever a group has no unique majority -- the same code on the same inputs gives a different label run to
    run. Measured on net_regions 2026-09-20: 3,489 of 55,728 regions (6.3%) have no unique recurrence_class and
    2,348 (4.2%) no unique dominant_motif, tie widths up to 4, and two consecutive runs disagreed on 1,774 and
    1,175 of them respectively -- almost exactly half, which is what a fair coin on each tie predicts.

    `.sort().first()` makes it reproducible. It does NOT make it meaningful: a two-bin region split one 'shared'
    and one 'private' has no modal class, and alphabetical order is not a tie-break anyone should read into.
    That is why the tie width ships alongside by default -- a consumer can see `*_n_tied > 1` and know the label
    was arbitrary. Labels are heuristic; do not let one assert a majority the data does not contain.
    """
    import polars as pl
    a = alias or f"{col}_mode"
    out = [pl.col(col).mode().sort().first().alias(a)]
    if with_tie:
        out.append(pl.col(col).mode().len().cast(pl.Int32).alias(tie_alias or f"{a}_n_tied"))
    return out
