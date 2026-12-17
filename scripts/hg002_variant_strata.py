"""Attach per-variant GIAB-stratum flags to the HG002 truth-variant distortion tables, so
the WITHIN-stratum question can be asked: controlling for the difficult-region label, do
distorted truth variants genotype worse than non-distorted ones? That is the non-redundant
test the region-level enrichment cannot do.

Usage: hg002_variant_strata.py <tag>   (smvar | stvar)
"""
import os
import sys

import polars as pl

from gossamer import variants as V

TAG = sys.argv[1] if len(sys.argv) > 1 else "smvar"
D = "/scratch/twlab/Juan/GOSSAMER_Data/hg002/variants"
GIAB = "/ref/twlab/data/Common_References/GIAB_v3.6_genome_stratifications/GRCh38@all"
STRATA = [
    ("Union", "GRCh38_alldifficultregions", "alldifficult"),
    ("Union", "GRCh38_alllowmapandsegdupregions", "lowmap_or_segdup"),
    ("Mappability", "GRCh38_lowmappabilityall", "lowmappability"),
    ("SegmentalDuplications", "GRCh38_segdups", "segdups"),
    ("SegmentalDuplications", "GRCh38_segdups_gt10kb", "segdups_gt10kb"),
    ("OtherDifficult", "GRCh38_MHC", "MHC"),
    ("OtherDifficult", "GRCh38_KIR", "KIR"),
    ("OtherDifficult", "GRCh38_VDJ", "VDJ"),
    ("OtherDifficult", "GRCh38_L1H_gt500", "L1H_gt500"),
    ("LowComplexity", "GRCh38_AllTandemRepeats", "tandemrepeats"),
    ("LowComplexity", "GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5", "homopolymers"),
    ("GCcontent", "GRCh38_gc85_slop50", "gc85"),
    ("GCcontent", "GRCh38_gc15_slop50", "gc15"),
]

beds = {}
for cat, name, short in STRATA:
    p = f"{GIAB}/{cat}/{name}.bed.gz"
    if not os.path.exists(p):
        print(f"  MISSING {name}", flush=True); continue
    beds[short] = pl.read_csv(p, separator="\t", has_header=False, comment_prefix="#",
                              new_columns=["chrom", "start", "end"], infer_schema_length=0
                              ).select("chrom", pl.col("start").cast(pl.Int64),
                                       pl.col("end").cast(pl.Int64))

v = pl.read_parquet(f"{D}/HG002.{TAG}.distortion.parquet")
print(f"[{TAG}] {v.height:,} variants; attaching {len(beds)} GIAB strata", flush=True)
v = V.bed_membership_flags(v, beds)

# "hard to genotype" proxy from the truth GT: a no-call / partial-no-call (contains '.')
v = v.with_columns(pl.col("GT").str.contains(r"\.").alias("nocall"))

out = f"{D}/HG002.{TAG}.distortion.giab.parquet"
v.write_parquet(out)
print(f"[{TAG}] wrote {out}", flush=True)

# --- the non-redundant test: within each stratum, distorted vs simple bins ---
a = v.filter(pl.col("motif").is_not_null())
dist = (pl.col("motif") != "simple")
print(f"\n[{TAG}] WITHIN-STRATUM no-call rate: distorted bin vs simple bin "
      f"(does distortion add signal beyond the stratum label?)")
print(f"    {'stratum':18s} {'n_in':>10} {'nocall|distorted':>18} {'nocall|simple':>15} {'ratio':>7}")
for short in beds:
    s = a.filter(pl.col(f"in_{short}"))
    if s.height < 500:
        continue
    d = s.filter(dist); c = s.filter(~dist)
    if d.height < 50 or c.height < 50:
        continue
    nd = d["nocall"].mean(); nc = c["nocall"].mean()
    ratio = (nd / nc) if nc else float("nan")
    print(f"    {short:18s} {s.height:>10,} {nd*100:>17.1f}% {nc*100:>14.1f}% {ratio:>7.2f}")
