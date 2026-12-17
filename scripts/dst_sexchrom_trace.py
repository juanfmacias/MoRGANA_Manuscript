"""Where do chrX and chrY disappear between the packet and the D_ST tables?

The D_ST exploration found 22 contigs -- autosomes only. That is either correct (pCLAI makes
no ancestry call on the sex chromosomes, so every bin fails `cluster.is_not_null()`) or a
silent loss upstream. The difference matters: one is a stated limit of the ancestry data, the
other is a bug. This walks the chain and says which.

Chain:  motifs/annotations  ->  pclai_metrics.parquet  ->  cohort.dst_<metric>.parquet

Usage: dst_sexchrom_trace.py <packet_dir> [--n 3]
"""
import glob
import os
import sys

import polars as pl

PKT = sys.argv[1].rstrip("/")
N = int(sys.argv[sys.argv.index("--n") + 1]) if "--n" in sys.argv else 3
SEX = ["chrX", "chrY"]


def contig_counts(lf, col="contig"):
    return (lf.group_by(col).len().collect()
              .sort("len", descending=True))


print("=" * 78)
print("STEP 1 -- pclai_metrics.parquet (stage A output: distortion joined to ancestry)")
print("=" * 78)
preps = sorted(glob.glob(f"{PKT}/pclai/*.pclai_metrics.parquet"))[:N]
for p in preps:
    name = os.path.basename(p).replace(".pclai_metrics.parquet", "")
    lf = pl.scan_parquet(p)
    cols = lf.collect_schema().names()
    tot = contig_counts(lf)
    sex_rows = tot.filter(pl.col("contig").is_in(SEX))
    print(f"\n[{name}]  {len(tot)} contigs, {tot['len'].sum():,} bins")
    if sex_rows.height:
        for c, n in sex_rows.iter_rows():
            sub = lf.filter(pl.col("contig") == c)
            with_anc = sub.filter(pl.col("cluster").is_not_null()).select(pl.len()).collect().item()
            defin = (sub.filter(pl.col("is_definitional")).select(pl.len()).collect().item()
                     if "is_definitional" in cols else None)
            print(f"    {c}: {n:>9,} bins   with ancestry call {with_anc:>9,} "
                  f"({100*with_anc/n:5.1f}%)   definitional {defin}")
    else:
        print(f"    {'/'.join(SEX)}: ABSENT from this file entirely "
              f"-- lost BEFORE stage A, i.e. in the packet or the graph")
    got = tot["contig"].to_list()
    nnull = sum(1 for c in got if c is None)
    if nnull:
        nb = tot.filter(pl.col("contig").is_null())["len"].sum()
        print(f"    !! {nnull} NULL contig value(s), {nb:,} bins -- a bin with no contig")
    print(f"    contigs: {', '.join(sorted(c for c in got if c is not None))}")

print()
print("=" * 78)
print("STEP 2 -- the packet's own per-haplotype motif/annotation output")
print("=" * 78)
for pat in ("analysis/*.genes.distortion.parquet", "*.motifs.parquet",
            "analysis/*.ccre.distortion.parquet"):
    hits = sorted(glob.glob(f"{PKT}/{pat}"))[:1]
    if not hits:
        continue
    p = hits[0]
    lf = pl.scan_parquet(p)
    names = lf.collect_schema().names()
    ccol = next((c for c in ("contig", "chrom", "chromosome", "target_chrom")
                 if c in names), None)
    print(f"\n[{os.path.basename(p)}]  contig column = {ccol}")
    if ccol is None:
        print(f"    columns: {names[:12]}")
        continue
    tot = contig_counts(lf, ccol)
    got = sorted(c for c in tot[ccol].to_list() if c is not None)
    print(f"    {len(got)} contigs: {', '.join(got)}")
    print(f"    chrX present: {'chrX' in got}    chrY present: {'chrY' in got}")

print()
print("=" * 78)
print("STEP 3 -- cohort.dst_<metric>.parquet (stage B output, what the figures read)")
print("=" * 78)
for p in sorted(glob.glob(f"{PKT}/analysis/cohort.dst_*.parquet")):
    if ".ccre." in p or ".genes." in p:
        continue
    lf = pl.scan_parquet(p)
    got = sorted(c for c in contig_counts(lf)["contig"].to_list() if c is not None)
    print(f"  {os.path.basename(p):58s} {len(got):>3} contigs   "
          f"chrX {'chrX' in got}   chrY {'chrY' in got}")

print()
print("=" * 78)
print("VERDICT")
print("=" * 78)
print("If STEP 1 shows chrX/chrY present but with 0 ancestry calls -> pCLAI makes no call on")
print("the sex chromosomes and this is a STATED LIMIT of the ancestry data, not a bug: D_ST")
print("cannot be defined without an ancestry grouping.")
print("If STEP 1 shows them ABSENT while STEP 2 has them -> they are lost in pclai_prepare.py.")
print("If STEP 2 also lacks them -> they never entered the packet and the loss is upstream.")
