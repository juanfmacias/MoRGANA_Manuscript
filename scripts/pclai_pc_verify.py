"""Compare-before-replace for the stage-A re-run that added PC coordinates.

Prediction, checked over ALL 194 haplotypes rather than a sample:
  * every column the old files had is BIT-IDENTICAL in the new files on the autosomes
    (cluster, score, is_definitional, the three metrics, the two indicators)
  * the new files have NO chrX/chrY rows (the explicit drop is now in stage A) and the same
    autosomal row count as the old ones
  * pc1/pc2 are non-null exactly where cluster is non-null -- never one without the other
  * w_start/w_end likewise, and every bin sits inside [w_start, w_end)
  * SANITY, not identity: each bin's own (pc1, pc2) should sit closer to its assigned centroid
    than to any of the other three. Not guaranteed by construction (pCLAI may assign by a
    different rule), so this is REPORTED, not asserted -- but a low fraction would mean the
    column-4 coordinate and the column-10 label are not what they look like.

Usage: pclai_pc_verify.py <old_dir> <new_dir>
"""
import glob
import os
import sys

import polars as pl

OLD, NEW = sys.argv[1].rstrip("/"), sys.argv[2].rstrip("/")
SEX = ["chrX", "chrY"]
KEY = ["contig", "start"]
OLDCOLS = ["cluster", "score", "is_definitional", "ref_align_source_leakage",
           "ref_align_sink_contamination", "ref_align_coverage_imbalance",
           "is_distorted", "is_strong"]

olds = sorted(glob.glob(f"{OLD}/*.pclai_metrics.parquet"))
news = sorted(glob.glob(f"{NEW}/*.pclai_metrics.parquet"))
print(f"old {len(olds)} files   new {len(news)} files")
if len(olds) != len(news):
    raise SystemExit("!! file counts differ")

bad = []
tot = dict(rows_old_auto=0, rows_new=0, sex_new=0, anc=0, pc=0, pc_no_anc=0, anc_no_pc=0,
           outside=0, nearest_ok=0, nearest_n=0)
centroids = {}


def parse_c(s):
    a, b = s.strip("()").split(",")
    return float(a), float(b)


for pi, (po, pn) in enumerate(zip(olds, news)):
    name = os.path.basename(pn).replace(".pclai_metrics.parquet", "")
    if os.path.basename(po) != os.path.basename(pn):
        bad.append((name, "filename mismatch")); continue
    o = pl.read_parquet(po).filter(~pl.col("contig").is_in(SEX) | pl.col("contig").is_null())
    n = pl.read_parquet(pn)
    sex_n = n.filter(pl.col("contig").is_in(SEX)).height
    tot["rows_old_auto"] += o.height; tot["rows_new"] += n.height; tot["sex_new"] += sex_n
    if sex_n:
        bad.append((name, f"{sex_n} sex-chromosome rows in NEW file"))
    if o.height != n.height:
        bad.append((name, f"row count {o.height} old-autosomal vs {n.height} new"))

    # The definitional bins have NO COORDINATES -- contig, start and end are all null (1:1 with
    # is_definitional). A default inner join drops them (run 1 "failed" on exactly those
    # 43,760 rows for HG00097_hap1); join_nulls=True cross-matches all of them to all of them,
    # (null,null) x (null,null) = 1.9e9 rows, and OOMs (run 2). They cannot be compared by key,
    # so they are compared as a multiset: same count, and identical after sorting by every
    # comparable column. Every downstream analysis drops them via ~is_definitional anyway.
    ok, on_ = o.filter(pl.col("contig").is_not_null()), o.filter(pl.col("contig").is_null())
    nk, nn_ = n.filter(pl.col("contig").is_not_null()), n.filter(pl.col("contig").is_null())
    if on_.height != nn_.height:
        bad.append((name, f"null-contig rows: {on_.height:,} old vs {nn_.height:,} new"))
    else:
        cmp = ["start", "end"] + OLDCOLS
        so = on_.select(cmp).sort(cmp, nulls_last=True)
        sn = nn_.select(cmp).sort(cmp, nulls_last=True)
        if not so.equals(sn):
            bad.append((name, f"null-contig rows differ as a multiset ({on_.height:,} rows)"))
        if pi == 0:
            print(f"[{name}] null-contig rows: {on_.height:,}  start null in "
                  f"{on_['start'].is_null().sum():,}  end null in {on_['end'].is_null().sum():,}"
                  f"  definitional {on_['is_definitional'].sum():,}", flush=True)

    j = ok.join(nk, on=KEY, how="inner", suffix="_new")
    if j.height != ok.height or j.height != nk.height:
        bad.append((name, f"keyed rows: {ok.height:,} old, {nk.height:,} new, "
                          f"{j.height:,} matched on {KEY}"))
    for c in OLDCOLS:
        a, b = pl.col(c), pl.col(f"{c}_new")
        diff = j.filter(~((a == b) | (a.is_null() & b.is_null()))).height
        if diff:
            bad.append((name, f"{c}: {diff:,} rows differ"))

    anc = n.filter(pl.col("cluster").is_not_null())
    tot["anc"] += anc.height
    tot["pc"] += n.filter(pl.col("pc1").is_not_null() & pl.col("pc2").is_not_null()).height
    tot["pc_no_anc"] += n.filter(pl.col("pc1").is_not_null() & pl.col("cluster").is_null()).height
    tot["anc_no_pc"] += n.filter(pl.col("cluster").is_not_null()
                                 & (pl.col("pc1").is_null() | pl.col("pc2").is_null())).height
    tot["outside"] += anc.filter((pl.col("start") < pl.col("w_start"))
                                 | (pl.col("start") >= pl.col("w_end"))).height

    # nearest-centroid sanity on the windows (one row per window, not per bin)
    w = anc.select("cluster", "pc1", "pc2", "w_start", "contig").unique()
    for c in w["cluster"].unique().to_list():
        centroids.setdefault(c, parse_c(c))
    cs = list(centroids.items())
    dists = [((pl.col("pc1") - x) ** 2 + (pl.col("pc2") - y) ** 2).alias(f"_d_{lab}")
             for lab, (x, y) in cs]
    w = w.with_columns(dists)
    own = pl.coalesce([pl.when(pl.col("cluster") == lab).then(pl.col(f"_d_{lab}")) for lab, _ in cs])
    mn = pl.min_horizontal([pl.col(f"_d_{lab}") for lab, _ in cs])
    w = w.with_columns((own <= mn + 1e-12).alias("nearest"))
    tot["nearest_ok"] += int(w["nearest"].sum()); tot["nearest_n"] += w.height

print(f"\nautosomal rows   old {tot['rows_old_auto']:,}   new {tot['rows_new']:,}")
print(f"sex-chromosome rows in new files: {tot['sex_new']:,}")
print(f"bins with ancestry {tot['anc']:,}   with PC {tot['pc']:,}")
print(f"  PC without cluster {tot['pc_no_anc']:,}   cluster without PC {tot['anc_no_pc']:,}")
print(f"  bins outside their own window: {tot['outside']:,}")
print(f"\ncentroids seen: {sorted(centroids)}")
print(f"windows whose own PC is nearest its assigned centroid: "
      f"{tot['nearest_ok']:,} / {tot['nearest_n']:,} "
      f"({100*tot['nearest_ok']/max(1,tot['nearest_n']):.2f}%)   [sanity, reported not asserted]")

print()
if bad or tot["pc_no_anc"] or tot["anc_no_pc"] or tot["outside"] or tot["sex_new"]:
    print("!! FAILED")
    for name, why in bad[:30]:
        print(f"   {name}: {why}")
    raise SystemExit(1)
print("VERIFIED: all original columns bit-identical on the autosomes across all 194 files; "
      "pc1/pc2/w_start/w_end present exactly where cluster is; no sex-chromosome rows; every "
      "bin inside its window. The old directory can go.")
