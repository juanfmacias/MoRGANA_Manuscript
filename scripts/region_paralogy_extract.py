"""What does each haplotype's ASSEMBLY say about a region and its paralog, from the synteny edges.

The read-flow subgraph showed the IQCK block chr16:19,785–19,802 kb sending reads to
chr13:86,253–86,270 kb in every haplotype, more in one pCLAI cluster. The synteny partition is the
assembly-to-GRCh38 alignment binned the same way: PRIMARY edges are each donor bin's orthologous
GRCh38 mate, SECONDARY edges its other alignments (paralogy), both with aligned_bp. So per haplotype
this pulls, for the donor bins whose primary mate is in region A (the locus) and for those whose
primary mate is in region B (the paralog), every synteny edge they have -- which says (i) whether
the assembly's copy of A also aligns to B and how well (secondary aligned_bp to B), (ii) whether any
donor bin near A has FLIPPED its primary mate to B (the assembly's copy matches GRCh38's B better
than GRCh38's A), and (iii) how well the A copy aligns to A at all (primary aligned_bp per bin).
That is the sequence-level side of the read-flow result, still from the graph.

EMITS <out_dir>/<assembly>.parquet  one row per (donor bin, synteny edge):
      assembly set(A|B) DonorChrom DonorStart mate_chrom mate_start syn_class aligned_bp strand
      in_A in_B (whether the mate falls in region A / B)

Usage: region_paralogy_extract.py <graph_root> <assembly> <out_dir> --region chr16:19785000-19802000 --paralog chr13:86253000-86270000
"""
import os
import re
import sys

import polars as pl

sys.path.insert(0, "/scratch/twlab/Juan/GOSSAMER/src")
from gossamer import schema as S  # noqa: E402

ROOT, ASM, OUT = sys.argv[1], sys.argv[2], sys.argv[3].rstrip("/")
A = sys.argv[sys.argv.index("--region") + 1]
B = sys.argv[sys.argv.index("--paralog") + 1]
os.makedirs(OUT, exist_ok=True)


def parse(r):
    m = re.fullmatch(r"(\w+):(\d+)-(\d+)", r)
    return m.group(1), int(m.group(2)), int(m.group(3))


AC, ALO, AHI = parse(A)
BC, BLO, BHI = parse(B)
p = os.path.join(ROOT, f"assembly={ASM}", f"edge_type={S.EDGE_SYNTENY}", "data.parquet")
syn = (pl.scan_parquet(p)
         .filter(pl.col("TargetChrom") != S.SINK_NO_SYNTENY)
         .select("DonorChrom", "DonorStart", pl.col("TargetChrom").alias("mate_chrom"),
                 pl.col("TargetStart").alias("mate_start"), "syn_class", "aligned_bp", "strand"))
inA = (pl.col("mate_chrom") == AC) & (pl.col("mate_start") >= ALO) & (pl.col("mate_start") < AHI)
inB = (pl.col("mate_chrom") == BC) & (pl.col("mate_start") >= BLO) & (pl.col("mate_start") < BHI)
prim = pl.col("syn_class") == S.SYN_PRIMARY
binsA = syn.filter(prim & inA).select("DonorChrom", "DonorStart").unique().with_columns(pl.lit("A").alias("set"))
binsB = syn.filter(prim & inB).select("DonorChrom", "DonorStart").unique().with_columns(pl.lit("B").alias("set"))
bins = pl.concat([binsA, binsB]).collect()
allA = syn.join(binsA, on=["DonorChrom", "DonorStart"], how="semi").collect().with_columns(pl.lit("A").alias("set"))
allB = syn.join(binsB, on=["DonorChrom", "DonorStart"], how="semi").collect().with_columns(pl.lit("B").alias("set"))
out = (pl.concat([allA, allB]).with_columns(inA.alias("in_A"), inB.alias("in_B"), pl.lit(ASM).alias("assembly"))
         .select("assembly", "set", "DonorChrom", "DonorStart", "mate_chrom", "mate_start", "syn_class",
                 "aligned_bp", "strand", "in_A", "in_B"))
out.write_parquet(f"{OUT}/{ASM}.parquet")

nA = binsA.collect().height; nB = binsB.collect().height
print(f"[{ASM}] A={A}: {nA} donor bins primary-mated ({sorted(allA['DonorChrom'].unique().to_list())}); "
      f"B={B}: {nB} donor bins primary-mated ({sorted(allB['DonorChrom'].unique().to_list())})")
sec = allA.filter((pl.col("syn_class") != S.SYN_PRIMARY))
secB = sec.filter(inB)
print(f"  A bins' secondary edges: {sec.height} ({sec['aligned_bp'].sum():,} bp); of which into B: {secB.height} "
      f"({secB['aligned_bp'].sum():,} bp) over {secB.select('DonorChrom','DonorStart').n_unique()} bins")
pa = allA.filter(prim & inA)
print(f"  A bins' primary aligned_bp into A: {pa['aligned_bp'].sum():,} bp over {pa.select('DonorChrom','DonorStart').n_unique()} bins "
      f"(mean {pa['aligned_bp'].sum() / max(1, pa.select('DonorChrom','DonorStart').n_unique()):.0f} bp/bin)")
# donor bins near the A copy (same donor chrom, within 50 kb of the A bins) whose PRIMARY mate is in B = flipped copy
if nA:
    dc = allA["DonorChrom"][0]; lo = allA["DonorStart"].min() - 50_000; hi = allA["DonorStart"].max() + 50_000
    flipped = (syn.filter(prim & inB & (pl.col("DonorChrom") == dc) & (pl.col("DonorStart") >= lo) & (pl.col("DonorStart") <= hi))
                  .collect())
    print(f"  donor bins on {dc}:{lo:,}-{hi:,} whose PRIMARY mate is in B (flipped): {flipped.height}"
          + (f"  e.g. {flipped['DonorStart'][0]:,} -> {flipped['mate_chrom'][0]}:{flipped['mate_start'][0]:,}" if flipped.height else ""))
print(f"-> {OUT}/{ASM}.parquet   {out.height:,} rows")
