"""Why did the 456-haplotype D_ST tables report 4,190,243 reference intervals?

At 194 haplotypes the union of ancestry-called autosomal bins was 2,740,609. GRCh38's autosomes
hold ~2.88M 1 kb bins, so no union of bins across haplotypes can reach 4.19M. Either the
(contig, start, end) key is being split -- the same physical bin appearing under two keys in
different files -- or rows are duplicated. The three null jobs' identity-check failures
(unpermuted partition != table dst_value, deltas to 0.38) are what partial groups would look
like from the other side.

This localises it WITHOUT guessing:
  1. one OLD haplotype (batch01) vs one NEW (batch05), stage-A prep file: rows, distinct keys,
     start % 1000, end - start, dtypes.
  2. the same two haplotypes' stage-1 motifs.parquet reference track -- if the split is already
     there, it comes from MoRGANA's graph (TargetStart), not from pclai_prepare.py.
  3. distinct (contig, start, end) over the 194 old prep files, over the 262 new ones, and over
     all 456 -- per-file distinct then union, never a concat-then-unique.
  4. the 456 leakage D_ST table: rows, distinct keys, duplicate keys, n_hap max (must be <= 456).

Usage: pclai_key_consistency.py <packet_dir> <old_manifest> <new_manifest>
"""
import sys

import polars as pl

PKT, OLDM, NEWM = sys.argv[1].rstrip("/"), sys.argv[2], sys.argv[3]
KEY = ["contig", "start", "end"]
OLD_H, NEW_H = "HG00097_hap1", "HG02155_hap1"


def hap_list(m):
    """Haplotypes in a manifest THAT HAVE a prep file. The 196 packet manifest includes HG00272
    x2, which have no pCLAI and so no prep file; skipped and counted, not crashed on."""
    import os
    names = [l.split("\t")[0] for l in open(m) if l.strip() and not l.startswith("#")]
    have = [h for h in names if os.path.exists(f"{PKT}/pclai/{h}.pclai_metrics.parquet")]
    if len(have) != len(names):
        print(f"   ({m}: {len(names) - len(have)} haplotype(s) without a prep file skipped: "
              f"{[h for h in names if h not in set(have)][:4]})")
    return have


def describe_prep(h):
    p = f"{PKT}/pclai/{h}.pclai_metrics.parquet"
    lf = (pl.scan_parquet(p).filter(pl.col("contig").is_not_null()))
    sch = pl.scan_parquet(p).collect_schema()
    d = lf.select(KEY).collect()
    print(f"\n[{h}] prep  dtypes start={sch['start']} end={sch['end']}")
    print(f"   rows {d.height:,}   distinct (contig,start) {d.select('contig','start').n_unique():,}"
          f"   distinct (contig,start,end) {d.n_unique():,}")
    print("   start % 1000 :", dict(d.select((pl.col("start") % 1000).alias("r")).group_by("r").len()
                                     .sort("len", descending=True).head(4).iter_rows()))
    print("   end - start  :", dict(d.select((pl.col("end") - pl.col("start")).alias("w")).group_by("w").len()
                                     .sort("len", descending=True).head(4).iter_rows()))
    print("   contigs      :", d["contig"].n_unique(), " first/last start on chr1:",
          d.filter(pl.col("contig") == "chr1")["start"].min(), d.filter(pl.col("contig") == "chr1")["start"].max())
    return d


def describe_motifs(h):
    p = f"{PKT}/{h}.motifs.parquet"
    d = (pl.scan_parquet(p).filter(pl.col("coordinate_system") == "reference")
           .select(KEY).collect())
    print(f"[{h}] motifs(reference)  rows {d.height:,}  distinct keys {d.n_unique():,}")
    print("   start % 1000 :", dict(d.select((pl.col("start") % 1000).alias("r")).group_by("r").len()
                                     .sort("len", descending=True).head(4).iter_rows()))
    print("   end - start  :", dict(d.select((pl.col("end") - pl.col("start")).alias("w")).group_by("w").len()
                                     .sort("len", descending=True).head(4).iter_rows()))


print("=" * 80); print("1+2. ONE OLD vs ONE NEW haplotype"); print("=" * 80)
d_old, d_new = describe_prep(OLD_H), describe_prep(NEW_H)
describe_motifs(OLD_H); describe_motifs(NEW_H)
both = d_old.join(d_new, on=KEY, how="inner").height
onlyo = d_old.join(d_new, on=["contig", "start"], how="anti").height
print(f"\n   keys shared by the two: {both:,}   old (contig,start) absent from new: {onlyo:,}")
# same start, different end?
j = d_old.join(d_new, on=["contig", "start"], how="inner", suffix="_new")
print(f"   same (contig,start) but DIFFERENT end: {j.filter(pl.col('end') != pl.col('end_new')).height:,}")

print("\n" + "=" * 80); print("3. DISTINCT KEYS: old 194 vs new 262 vs all 456 (per-file distinct, then union)"); print("=" * 80)


def union_keys(haps):
    """Running union, one file at a time. Concatenating all 456 files' keys first is 1.26e9
    rows (456 x 2.77M) -- that is what OOM'd job 46732345 at 64 G. Folding keeps the working
    set at two genomes of keys (~6M rows) regardless of cohort size, and the result is the
    same set."""
    u = None
    for i, h in enumerate(haps, 1):
        part = (pl.scan_parquet(f"{PKT}/pclai/{h}.pclai_metrics.parquet")
                  .filter(pl.col("contig").is_not_null() & pl.col("cluster").is_not_null())
                  .select(KEY).unique().collect())
        u = part if u is None else pl.concat([u, part]).unique()
        if i % 50 == 0 or i == len(haps):
            print(f"      union after {i:>3}/{len(haps)} files: {u.height:,} keys", flush=True)
    return u


old, new = hap_list(OLDM), hap_list(NEWM)
old = [h for h in old if h not in set(new)]
u_old, u_new = union_keys(old), union_keys(new)
u_all = pl.concat([u_old, u_new]).unique()
print(f"   old {len(old)} haps: {u_old.height:,} keys   new {len(new)} haps: {u_new.height:,} keys   union: {u_all.height:,}")
print(f"   keys in BOTH: {u_old.join(u_new, on=KEY, how='inner').height:,}   old-only: {u_old.join(u_new, on=KEY, how='anti').height:,}   new-only: {u_new.join(u_old, on=KEY, how='anti').height:,}")
print("   union start % 1000 :", dict(u_all.select((pl.col("start") % 1000).alias("r")).group_by("r").len()
                                        .sort("len", descending=True).head(4).iter_rows()))
print("   union end - start  :", dict(u_all.select((pl.col("end") - pl.col("start")).alias("w")).group_by("w").len()
                                        .sort("len", descending=True).head(4).iter_rows()))
cs = u_all.select("contig", "start").n_unique()
print(f"   distinct (contig,start) in union: {cs:,}  -> keys per (contig,start): {u_all.height / cs:.3f}")

print("\n" + "=" * 80); print("4. THE 456 LEAKAGE D_ST TABLE"); print("=" * 80)
t = pl.read_parquet(f"{PKT}/analysis/cohort.dst_ref_align_source_leakage.parquet",
                    columns=KEY + ["n_hap", "n_clusters", "dst_value"])
print(f"   rows {t.height:,}   distinct keys {t.n_unique(subset=KEY):,}   n_hap max {t['n_hap'].max()}  "
      f"n_hap>456: {t.filter(pl.col('n_hap') > 456).height:,}")
print("   n_hap distribution (top):", dict(t.group_by("n_hap").len().sort("len", descending=True).head(5).iter_rows()))
print("   start % 1000 :", dict(t.select((pl.col("start") % 1000).alias("r")).group_by("r").len()
                                 .sort("len", descending=True).head(4).iter_rows()))
print("   end - start  :", dict(t.select((pl.col("end") - pl.col("start")).alias("w")).group_by("w").len()
                                 .sort("len", descending=True).head(4).iter_rows()))
