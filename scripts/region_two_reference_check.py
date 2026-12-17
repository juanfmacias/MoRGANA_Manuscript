"""Same reads, same donor bins, two references: does the region's trans-chromosomal leak exist
against reference B (CHM13) as it does against reference A (GRCh38)?

The IQCK block chr16:19,785-19,802 kb (GRCh38) loses reads to GRCh38 chr13:86.25-86.27 Mb in all
464 HPRC haplotypes, and no assembly carries that chr13 copy. If the chr13 block is a GRCh38-specific
copy, then against a reference without it the same reads should stay home. HG002 has both arms
built from the SAME reads: transport_graph (GRCh38) and transport_graph_chm13 (T2T-CHM13v2).

Per assembly: (1) donor bins whose PRIMARY GRCh38 mate lies in the region (from arm A's synteny);
(2) for BOTH arms, those donor bins' primary mate in that arm's reference and every read edge
leaving them, classified on_locus / same_chrom_off / other_chrom / unaligned against that arm's
mate (+-tol); (3) side-by-side fractions and destinations. Donor coordinates are the common key,
so no liftover is involved.

Usage: region_two_reference_check.py <rootA> <rootB> <labelA> <labelB> <assembly> --region chr16:19785000-19802000 [--tol 1]
"""
import os
import re
import sys

import polars as pl

sys.path.insert(0, "/scratch/twlab/Juan/GOSSAMER/src")
from gossamer import schema as S  # noqa: E402

ROOT_A, ROOT_B, LAB_A, LAB_B, ASM = sys.argv[1:6]
REGION = sys.argv[sys.argv.index("--region") + 1]
TOL = int(sys.argv[sys.argv.index("--tol") + 1]) if "--tol" in sys.argv else 1
BIN = 1000
m = re.fullmatch(r"(\w+):(\d+)-(\d+)", REGION)
CHROM, LO, HI = m.group(1), int(m.group(2)), int(m.group(3))
MQ = ["Mapq0", "MapqLow", "MapqMid", "MapqHigh"]


def part(root, et):
    """A hive-partitioned graph root, or a single stitched transport-graph file (GOSSAMER's
    per-assembly stitched copy carries all three edge types with an `edge_type` column)."""
    if root.endswith(".parquet"):
        return pl.scan_parquet(root).filter((pl.col("edge_type") == et) & (pl.col("assembly") == ASM))
    p = os.path.join(root, f"assembly={ASM}", f"edge_type={et}", "data.parquet")
    if not os.path.exists(p):
        raise SystemExit(f"missing partition: {p}")
    return pl.scan_parquet(p)


def primary_mates(root):
    return (part(root, S.EDGE_SYNTENY)
              .filter((pl.col("syn_class") == S.SYN_PRIMARY) & (pl.col("TargetChrom") != S.SINK_NO_SYNTENY))
              .select("DonorChrom", "DonorStart", pl.col("TargetChrom").alias("mate_chrom"),
                      pl.col("TargetStart").alias("mate_start"), "aligned_bp"))


synA = primary_mates(ROOT_A)
src = (synA.filter((pl.col("mate_chrom") == CHROM) & (pl.col("mate_start") >= LO) & (pl.col("mate_start") < HI))
           .select("DonorChrom", "DonorStart").unique().collect())
print(f"[{ASM}] {src.height} donor bins have their primary {LAB_A} mate in {REGION} "
      f"(donor {sorted(src['DonorChrom'].unique().to_list())} {src['DonorStart'].min():,}-{src['DonorStart'].max():,})", flush=True)


def arm(root, lab):
    mates = primary_mates(root).join(src.lazy(), on=["DonorChrom", "DonorStart"], how="semi").collect()
    home = mates.group_by("mate_chrom").agg(pl.col("DonorStart").n_unique().alias("bins"), pl.col("mate_start").min().alias("lo"),
                                            pl.col("mate_start").max().alias("hi")).sort("bins", descending=True)
    print(f"\n== {lab}: where the same donor bins map (primary mates):")
    print(home)
    reads = (part(root, S.EDGE_READ_DONOR2REF).select("DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count", *MQ)
               .join(src.lazy(), on=["DonorChrom", "DonorStart"], how="semi").collect())
    j = reads.join(mates, on=["DonorChrom", "DonorStart"], how="left")
    j = j.with_columns(((pl.col("TargetChrom") == pl.col("mate_chrom"))
                        & ((pl.col("TargetStart") - pl.col("mate_start")).abs() <= TOL * BIN)).alias("_hit"))
    keys = ["DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count"] + MQ
    g = (j.group_by(keys, maintain_order=True)
           .agg(pl.col("_hit").any().alias("on_locus"), pl.col("mate_chrom").first()))
    main_chrom = home["mate_chrom"][0] if home.height else CHROM
    g = g.with_columns(pl.when(pl.col("TargetChrom").is_in(list(S.SINKS))).then(pl.lit("unaligned"))
                         .when(pl.col("on_locus")).then(pl.lit("on_locus"))
                         .when(pl.col("TargetChrom") == main_chrom).then(pl.lit("same_chrom_off"))
                         .otherwise(pl.lit("other_chrom")).alias("cls"))
    tot = g["Count"].sum()
    by = g.group_by("cls").agg(pl.col("Count").sum().alias("bp")).with_columns((pl.col("bp") / tot).alias("frac")).sort("cls")
    print(f"   read mass from these bins: {tot:,} bp")
    with pl.Config(float_precision=4):
        print(by)
    # off-locus destinations, both classes (an intra-chromosomal paralog such as SORD2P is same_chrom_off, 2026-09-12);
    # same_chrom_off destinations are merged into 10 kb blocks so a paralog shows as one row with its extent
    off = (g.filter(pl.col("cls").is_in(["other_chrom", "same_chrom_off"]))
             .with_columns(pl.when(pl.col("cls") == "same_chrom_off").then((pl.col("TargetStart") // 10000) * 10000).otherwise(pl.lit(None)).alias("block"))
             .group_by("cls", "TargetChrom", "block")
             .agg(pl.col("Count").sum().alias("bp"), pl.col("TargetStart").min().alias("lo"), pl.col("TargetStart").max().alias("hi"),
                  (pl.col("Mapq0").sum() / pl.col("Count").sum()).alias("mapq0_frac"),
                  (pl.col("MapqMid").sum() / pl.col("Count").sum()).alias("mapqmid_frac"))
             .drop("block").sort("bp", descending=True))
    with pl.Config(float_precision=3, tbl_rows=20):
        print("   off-locus destinations (other_chrom by chromosome; same_chrom_off by 10 kb block):")
        print(off.head(15) if off.height else "   (none)")
    per_bin = (g.join(mates.group_by("DonorChrom", "DonorStart").agg(pl.col("mate_start").first()), on=["DonorChrom", "DonorStart"])
                .group_by("DonorStart", "mate_start").agg(pl.col("Count").sum().alias("bp"),
                                                          pl.col("Count").filter(pl.col("cls") == "other_chrom").sum().alias("oc_bp"),
                                                          pl.col("Count").filter(pl.col("cls").is_in(["other_chrom", "same_chrom_off"])).sum().alias("off_bp"))
                .with_columns((pl.col("oc_bp") / pl.col("bp")).alias("oc_frac"), (pl.col("off_bp") / pl.col("bp")).alias("off_frac")).sort("DonorStart"))
    return by, per_bin


byA, pbA = arm(ROOT_A, LAB_A)
byB, pbB = arm(ROOT_B, LAB_B)
side = pbA.select("DonorStart", pl.col("mate_start").alias(f"{LAB_A}_mate"), pl.col("off_frac").alias(f"{LAB_A}_off_locus"), pl.col("oc_frac").alias(f"{LAB_A}_other_chrom")).join(
       pbB.select("DonorStart", pl.col("mate_start").alias(f"{LAB_B}_mate"), pl.col("off_frac").alias(f"{LAB_B}_off_locus"), pl.col("oc_frac").alias(f"{LAB_B}_other_chrom")),
       on="DonorStart", how="full", coalesce=True).sort("DonorStart")
with pl.Config(tbl_rows=80, tbl_width_chars=190, float_precision=3):
    print(f"\n== per donor bin: fraction of its reads leaving the locus (off_locus = same chrom off + other chrom; other_chrom alone beside it), {LAB_A} vs {LAB_B}:")
    print(side)
