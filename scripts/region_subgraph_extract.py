"""Pull the transport SUBGRAPH tied to one GRCh38 region for one haplotype, both arms, both sides.

Juan, 2026-09-09: IQCK (chr16:19,645,447-19,929,474) shows ancestry-stratified error -- "help me
sort out why, by first pulling the subgraphs tied to this region for all the donors. Specifically
I think there are trans-chromosomal read-flow edges that occur at a higher rate in individuals of
one ancestry cluster."

Two sides of the region, each classified against the synteny expectation the metrics use
(PRIMARY synteny mate, +- tol bins -- operators/synteny.acceptable_pairs):

  SOURCE side  donor bins whose primary synteny mate lies IN the region (the reads that SHOULD
               land here). Every read edge leaving them is classified by where it landed:
                 on_locus        within tol of one of the bin's primary mates
                 same_chrom_off  on the region's chromosome but off the mate
                 other_chrom     on another chromosome            <- the trans-chromosomal flow
                 unaligned       the `unaligned` sink
               Done for BOTH arms: read_donor2ref (vs the GRCh38 mate) and read_donor2donor
               (vs the donor bin's own coordinates) -- the second is the reference-independent
               floor for the same sources, so reference-induced vs intrinsic can be told apart.
  SINK side    read_donor2ref edges LANDING in the region, classified by the origin bin's own
               primary mate: expected (mate within tol of the landing bin), same_chrom_import,
               other_chrom_import (mate on another chromosome -- who is flowing IN), no_synteny.

Edges are kept individually (with MAPQ strata and the first primary mate), so the roll-up can
ask where the mass goes, from where, and at what mapping quality, per haplotype and per
pCLAI cluster. Nothing is aggregated away here.

EMITS  <out_dir>/<assembly>.parquet  columns: assembly side arm DonorChrom DonorStart TargetChrom
       TargetStart Count Mapq0 MapqLow MapqMid MapqHigh mate_chrom mate_start n_mates cls

Usage: region_subgraph_extract.py <graph_root> <assembly> <out_dir> --region chr16:19645000-19930000 [--tol 1] [--bin 1000]
"""
import os
import re
import sys

import polars as pl

sys.path.insert(0, "/scratch/twlab/Juan/GOSSAMER/src")
from gossamer import schema as S  # noqa: E402

ROOT, ASM, OUT = sys.argv[1], sys.argv[2], sys.argv[3].rstrip("/")
REGION = sys.argv[sys.argv.index("--region") + 1]
TOL = int(sys.argv[sys.argv.index("--tol") + 1]) if "--tol" in sys.argv else 1
BIN = int(sys.argv[sys.argv.index("--bin") + 1]) if "--bin" in sys.argv else 1000
m = re.fullmatch(r"(\w+):(\d+)-(\d+)", REGION)
CHROM, LO, HI = m.group(1), int(m.group(2)), int(m.group(3))
os.makedirs(OUT, exist_ok=True)
MQ = ["Mapq0", "MapqLow", "MapqMid", "MapqHigh"]


def part(edge_type):
    p = os.path.join(ROOT, f"assembly={ASM}", f"edge_type={edge_type}", "data.parquet")
    if not os.path.exists(p):
        raise SystemExit(f"missing partition: {p}")
    return pl.scan_parquet(p)


# ---------------------------------------------------------------- synteny (primary mates)
syn = (part(S.EDGE_SYNTENY)
         .filter((pl.col("syn_class") == S.SYN_PRIMARY) & (pl.col("TargetChrom") != S.SINK_NO_SYNTENY))
         .select("DonorChrom", "DonorStart", pl.col("TargetChrom").alias("mate_chrom"),
                 pl.col("TargetStart").alias("mate_start"), "aligned_bp"))
in_region = (pl.col("mate_chrom") == CHROM) & (pl.col("mate_start") >= LO) & (pl.col("mate_start") < HI)
src_bins = syn.filter(in_region).select("DonorChrom", "DonorStart").unique().collect()
src_mates = syn.join(src_bins.lazy(), on=["DonorChrom", "DonorStart"], how="semi").collect()
print(f"[{ASM}] {REGION}: {src_bins.height:,} donor bins have a primary mate in the region "
      f"({src_mates.height:,} primary mates; donor chroms {sorted(src_bins['DonorChrom'].unique().to_list())})",
      flush=True)


def classify_source(reads, arm):
    """reads: edges leaving the source bins. Landing classified against the primary mates
    (donor2ref) or against the donor bin's own coordinates (donor2donor)."""
    if arm == "donor2ref":
        j = reads.join(src_mates, on=["DonorChrom", "DonorStart"], how="left")
        j = j.with_columns(((pl.col("TargetChrom") == pl.col("mate_chrom"))
                            & ((pl.col("TargetStart") - pl.col("mate_start")).abs() <= TOL * BIN)).alias("_hit"))
        keys = ["DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count"] + MQ
        g = (j.group_by(keys, maintain_order=True)
               .agg(pl.col("_hit").any().alias("on_locus"), pl.col("mate_chrom").first(),
                    pl.col("mate_start").first(), pl.col("mate_chrom").count().alias("n_mates")))
        home = pl.lit(CHROM)
    else:
        g = (reads.join(src_mates.group_by("DonorChrom", "DonorStart")
                               .agg(pl.col("mate_chrom").first(), pl.col("mate_start").first(),
                                    pl.len().alias("n_mates")),
                        on=["DonorChrom", "DonorStart"], how="left")
                  .with_columns(((pl.col("TargetChrom") == pl.col("DonorChrom"))
                                 & ((pl.col("TargetStart") - pl.col("DonorStart")).abs() <= TOL * BIN)).alias("on_locus")))
        home = pl.col("DonorChrom")
    return (g.with_columns(pl.when(pl.col("TargetChrom").is_in(list(S.SINKS))).then(pl.lit("unaligned"))
                             .when(pl.col("on_locus")).then(pl.lit("on_locus"))
                             .when(pl.col("TargetChrom") == home).then(pl.lit("same_chrom_off"))
                             .otherwise(pl.lit("other_chrom")).alias("cls"))
              .with_columns(pl.lit("source").alias("side"), pl.lit(arm).alias("arm"))
              .drop("on_locus"))


frames = []
for et, arm in ((S.EDGE_READ_DONOR2REF, "donor2ref"), (S.EDGE_READ_DONOR2DONOR, "donor2donor")):
    r = (part(et).select("DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count", *MQ)
                 .join(src_bins.lazy(), on=["DonorChrom", "DonorStart"], how="semi").collect())
    c = classify_source(r, arm)
    frames.append(c)
    tot = c["Count"].sum()
    by = c.group_by("cls").agg(pl.col("Count").sum()).sort("cls")
    print(f"  source/{arm:11s} {tot:>14,} bp  " + "  ".join(f"{k} {v/tot:.4f}" for k, v in by.iter_rows()) if tot else
          f"  source/{arm}: no read mass", flush=True)

# ---------------------------------------------------------------- sink side (donor2ref landing in region)
sink = (part(S.EDGE_READ_DONOR2REF)
          .filter((pl.col("TargetChrom") == CHROM) & (pl.col("TargetStart") >= LO) & (pl.col("TargetStart") < HI))
          .select("DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count", *MQ).collect())
mates_all = (syn.join(sink.select("DonorChrom", "DonorStart").unique().lazy(), on=["DonorChrom", "DonorStart"], how="semi")
                .collect())
j = sink.join(mates_all, on=["DonorChrom", "DonorStart"], how="left")
j = j.with_columns(((pl.col("TargetChrom") == pl.col("mate_chrom"))
                    & ((pl.col("TargetStart") - pl.col("mate_start")).abs() <= TOL * BIN)).alias("_hit"))
keys = ["DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count"] + MQ
sk = (j.group_by(keys, maintain_order=True)
        .agg(pl.col("_hit").any().alias("expected"), pl.col("mate_chrom").first(),
             pl.col("mate_start").first(), pl.col("mate_chrom").count().alias("n_mates"))
        .with_columns(pl.when(pl.col("expected")).then(pl.lit("expected"))
                        .when(pl.col("n_mates") == 0).then(pl.lit("no_synteny"))
                        .when(pl.col("mate_chrom") == CHROM).then(pl.lit("same_chrom_import"))
                        .otherwise(pl.lit("other_chrom_import")).alias("cls"))
        .with_columns(pl.lit("sink").alias("side"), pl.lit("donor2ref").alias("arm"))
        .drop("expected"))
frames.append(sk)
tot = sk["Count"].sum()
by = sk.group_by("cls").agg(pl.col("Count").sum()).sort("cls")
print(f"  sink/donor2ref     {tot:>14,} bp  " + "  ".join(f"{k} {v/tot:.4f}" for k, v in by.iter_rows()), flush=True)

cols = ["assembly", "side", "arm", "DonorChrom", "DonorStart", "TargetChrom", "TargetStart", "Count",
        *MQ, "mate_chrom", "mate_start", "n_mates", "cls"]
out = pl.concat([f.with_columns(pl.lit(ASM).alias("assembly")).select(cols) for f in frames], how="vertical_relaxed")
out.write_parquet(f"{OUT}/{ASM}.parquet")
print(f"-> {OUT}/{ASM}.parquet   {out.height:,} edges", flush=True)

# where does the trans-chromosomal source mass go (donor2ref)?
oc = (out.filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref") & (pl.col("cls") == "other_chrom"))
         .group_by("TargetChrom").agg(pl.col("Count").sum().alias("bp"), pl.len().alias("edges"))
         .sort("bp", descending=True))
if oc.height:
    print("  other_chrom destinations (donor2ref, source side):", ", ".join(f"{c}:{b:,}" for c, b, _ in oc.head(8).iter_rows()))
