"""D_ST intersected with functional annotations — per gene and per cCRE.

Juan, 2026-09-02: "intersect these population differentiation metrics with functional
annotations. cCREs and genes."

D_ST is per GRCh38 1 kb interval; GENCODE genes and SCREEN cCREs are GRCh38 features. Same
coordinate system, same bin grid as the packet, so this is the ordinary per-element
aggregation `features.annotate_features` already does — the only work is reshaping the D_ST
tables from wide into the long annotation format it consumes.

ONE THING THAT MATTERS FOR HOW YOU RANK THESE. `annotate_features` computes `__pooled` as
sum(numerator)/sum(denominator), which is the column to rank on for a ratio metric. **D_ST
has no numerator/denominator** — it is a variance-partition coefficient, not a mass ratio —
so `__pooled` is NULL for every column here, by construction and not by failure. Rank on
`__bpmean` instead: the base-pair-weighted mean over the feature's bins, which handles
partial bins at feature edges. `__mean` is the unweighted alternative and lets one small
bin at a gene's edge count as much as a large interior one.

Emitted per quantity per metric, so column names are:
    dst_value.<metric>__bpmean     dst_presence.<metric>__bpmean     etc.

`dst_magnitude` is deliberately NOT carried: it is null for both motif indicators by
construction (their values are 0/1, so "magnitude among distorted haplotypes" is degenerate)
and carrying half-null columns invites ranking on them.
"""
import glob, os, sys
import polars as pl
from gossamer import features as F

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
ANA = f"{D}/analysis"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
BIN = 1000                     # the packet's reference bin size; D_ST inherits it

# ---- reshape every D_ST table into the long annotation format ----
long = []
for p in sorted(glob.glob(f"{ANA}/cohort.dst_*.parquet")):
    metric = os.path.basename(p).replace("cohort.dst_", "").replace(".parquet", "")
    d = pl.read_parquet(p)
    for q in ("dst_value", "dst_presence"):
        if q not in d.columns:
            continue
        long.append(
            d.select("contig", "start", "end",
                     pl.col(q).alias("metric_value"))
             .drop_nulls("metric_value")
             .with_columns(
                 pl.lit(f"{q}.{metric}").alias("metric_name"),
                 pl.lit("reference").alias("coordinate_system"),
                 pl.lit(None, dtype=pl.Float64).alias("numerator"),
                 pl.lit(None, dtype=pl.Float64).alias("denominator"),
                 pl.lit("ok").alias("status")))
        print(f"  {q}.{metric}: {long[-1].height:,} intervals", flush=True)
ann = pl.concat(long, how="vertical")
print(f"long annotation frame: {ann.height:,} rows, "
      f"{ann['metric_name'].n_unique()} metric columns\n", flush=True)

METRICS = sorted(ann["metric_name"].unique().to_list())

# ---- genes ----
g = F.load_features(GTF, feature="exon", group_by="gene_name")
t = F.annotate_features(g, ann, bin_size=BIN, coordinate="reference", metrics=METRICS)
t.write_parquet(f"{ANA}/cohort.dst.genes.parquet")
t.write_csv(f"{ANA}/cohort.dst.genes.tsv", separator="\t")
print(f"genes: {t.height:,} x {t.width} -> cohort.dst.genes.parquet", flush=True)

# ---- cCREs, all three SCREEN classes in one table ----
parts = []
for cls in ("PLS", "pELS", "dELS"):
    f = F.read_bed(f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz")
    x = F.annotate_features(f, ann, bin_size=BIN, coordinate="reference", metrics=METRICS)
    parts.append(x.with_columns(pl.lit(cls).alias("ccre_class")))
    print(f"  cCRE {cls}: {x.height:,}", flush=True)
c = pl.concat(parts, how="vertical")
c.write_parquet(f"{ANA}/cohort.dst.ccre.parquet")
print(f"cCREs: {c.height:,} x {c.width} -> cohort.dst.ccre.parquet", flush=True)
