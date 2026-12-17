#!/usr/bin/env python3
"""Donor coordinates that FLOWED INTO a set of reference intervals.

Juan, 2026-09-12: "It should take a set of reference intervals and transport graphs. from which
you will identify the regions involved."

This is the first stage of the region-reads workflow. It answers, from measured flow rather than
from synteny: which donor bins sent reads into these reference intervals? Synteny would give the
orthologous locus only. Flow also catches the distal donors whose reads ESCAPE into the interval,
which is the whole point of asking -- a paralogue elsewhere in the donor that lands here is exactly
the thing under study.

Input : a read_donor2ref partition (parquet) of one assembly's transport graph, and a BED-like
        file of reference intervals (chrom, start, end; 0-based half-open).
Output: donor intervals (chrom, start, end) to simulate, merged and padded, plus a report of how
        much flow each donor bin contributed.

Bins are 1 kb and a bin OVERLAPS an interval if bin_start < end and bin_start + bin_size > start;
a bin is not required to be contained. Donor intervals are padded by --pad (default 457, the
longest production fragment) because a read whose fragment starts just outside a selected donor bin
still deposits bases inside it, and dropping those would clip the flow at the region's edges.
"""
import argparse, sys
import polars as pl


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--graph", required=True,
                    help="edge_type=read_donor2ref directory or parquet file")
    ap.add_argument("--intervals", required=True, help="BED-like: chrom<TAB>start<TAB>end")
    ap.add_argument("--out", required=True, help="donor intervals TSV")
    ap.add_argument("--report", help="per-donor-bin flow TSV (optional)")
    ap.add_argument("--bin-size", type=int, default=1000)
    ap.add_argument("--min-bp", type=int, default=1,
                    help="drop donor bins contributing fewer bp than this [1 = any flow]")
    ap.add_argument("--pad", type=int, default=457,
                    help="pad donor intervals by this many bp [457 = longest production fragment]")
    a = ap.parse_args()

    iv = []
    for line in open(a.intervals):
        if not line.strip() or line.startswith(("#", "track")):
            continue
        f = line.split()
        iv.append((f[0], int(f[1]), int(f[2])))
    if not iv:
        sys.exit(f"ABORT: no intervals read from {a.intervals}")

    src = a.graph if a.graph.endswith(".parquet") else a.graph.rstrip("/") + "/*.parquet"
    lf = pl.scan_parquet(src)

    cond = None
    for c, s, e in iv:
        # bin overlaps [s, e): bin_start < e and bin_start + bin_size > s
        this = ((pl.col("TargetChrom") == c)
                & (pl.col("TargetStart") < e)
                & (pl.col("TargetStart") + a.bin_size > s))
        cond = this if cond is None else (cond | this)

    df = (lf.filter(cond)
            .group_by(["DonorChrom", "DonorStart"])
            .agg(pl.col("Count").sum().alias("bp"),
                 pl.col("Mapq0").sum().alias("bp_mapq0"))
            .filter(pl.col("bp") >= a.min_bp)
            .sort(["DonorChrom", "DonorStart"])
            .collect())

    if df.height == 0:
        sys.exit("ABORT: no donor bin flowed into these intervals -- wrong graph, wrong chrom "
                 "names, or the intervals are outside this reference")

    if a.report:
        df.write_csv(a.report, separator="\t")

    # merge padded bins per donor contig
    rows, tot = [], 0
    for chrom, sub in df.group_by("DonorChrom", maintain_order=True):
        chrom = chrom[0] if isinstance(chrom, tuple) else chrom
        cur_s = cur_e = None
        for st in sub["DonorStart"].sort().to_list():
            s = max(0, st - a.pad); e = st + a.bin_size + a.pad
            if cur_s is None:
                cur_s, cur_e = s, e
            elif s <= cur_e:
                cur_e = max(cur_e, e)
            else:
                rows.append((chrom, cur_s, cur_e)); tot += cur_e - cur_s
                cur_s, cur_e = s, e
        if cur_s is not None:
            rows.append((chrom, cur_s, cur_e)); tot += cur_e - cur_s

    with open(a.out, "w") as fh:
        for c, s, e in rows:
            fh.write(f"{c}\t{s}\t{e}\n")

    flow = df["bp"].sum()
    print(f"  reference intervals : {len(iv)}")
    print(f"  donor bins with flow: {df.height}  on {df['DonorChrom'].n_unique()} contig(s)")
    print(f"  flow into intervals : {flow:,} bp  (mapq0 {df['bp_mapq0'].sum():,} bp)")
    print(f"  donor intervals out : {len(rows)}  spanning {tot:,} bp  (pad {a.pad}, min-bp {a.min_bp})")
    q = df["bp"].quantile
    print(f"  per-bin bp quantiles: min {df['bp'].min():,}  q25 {int(q(0.25)):,}  "
          f"median {int(q(0.5)):,}  q75 {int(q(0.75)):,}  max {df['bp'].max():,}")


if __name__ == "__main__":
    main()
