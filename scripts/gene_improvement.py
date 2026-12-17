"""Which genes are better represented by the donor assembly than by GRCh38 — all three
axes (source leakage, sink contamination, coverage imbalance), and now split by EXON vs
INTRON footprint so coding-specific rescue is separable from intron/locus mappability.

whole-locus columns are kept alongside exon/intron so locus / exon / intron show side by
side. Partition masking is bp-weighted (a bin straddling an exon boundary contributes to
each partition in proportion to its bp).

Usage: gene_improvement.py <assembly>     e.g. gene_improvement.py SMHT001_hap1
"""
import os
import sys

import polars as pl

from gossamer import features as F
from gossamer import spiders as sp
from gossamer.graph import TransportGraph

ASM = sys.argv[1] if len(sys.argv) > 1 else "SMHT001_hap1"
BIN = 1000
MIN_BP = 500
# argv: <assembly> [graph_root] [out_dir] -- defaults to the SMHT short-read cohort.
ROOT = sys.argv[2] if len(sys.argv) > 2 else "/scratch/twlab/Juan/MoRGANA_Data/SMaHT/readflow/transport_graph"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
OUT_DIR = sys.argv[3] if len(sys.argv) > 3 else "/scratch/twlab/Juan/GOSSAMER_Data/all_donors/analysis"
os.makedirs(OUT_DIR, exist_ok=True)

# (axis, Set-3 metric, floor metric, kind)
AXES = [
    ("leakage", "ref_align_source_leakage",
     "donor_align_source_leakage_on_reference", "fraction"),
    ("contamination", "ref_align_sink_contamination",
     "donor_align_sink_contamination_on_reference", "fraction"),
    ("coverage", "ref_align_coverage_imbalance",
     "donor_align_coverage_imbalance_on_reference", "logratio"),
]
METRICS = sorted({m for _, s3, fl, _ in AXES for m in (s3, fl)})

g = TransportGraph.from_root(ROOT, assembly=ASM, bin_size=BIN)
ann = sp.run_bundle(g, "improvement_on_reference", bin_size=BIN)
print(f"[{ASM}] {ann.height:,} reference-coordinate metric rows", flush=True)

genes = F.read_gtf(GTF, feature="gene", group_by="gene_name")

# --- whole-locus (unchanged) ---
tbl = F.annotate_features(genes, ann, bin_size=BIN, coordinate="reference",
                          metrics=METRICS, stats=("pooled", "bpmean", "n_bins"))

# --- exon / intron partitions, bp-weighted ---
exon_union, intron = F.gene_exon_intron_footprints(GTF, group_by="gene_name")
part = F.annotate_partitioned(ann, {"exon": exon_union, "intron": intron},
                              metrics=METRICS, bin_size=BIN, coordinate="reference",
                              min_bp=MIN_BP)
tbl = tbl.join(part, on="feature_id", how="left")


def improvement(pref, s3, fl, kind):
    """<pref> is '' for whole-locus (uses __pooled/__bpmean) or '_exon'/'_intron'."""
    if pref == "":
        ref = pl.col(f"{s3}__pooled"); flo = pl.col(f"{fl}__pooled")
        ref_cov = pl.col(f"{s3}__bpmean"); flo_cov = pl.col(f"{fl}__bpmean")
    else:
        ref = pl.col(f"{s3}{pref}__pooled"); flo = pl.col(f"{fl}{pref}__pooled")
        ref_cov = ref; flo_cov = flo   # partition coverage pooled is the obs/exp ratio
    if kind == "fraction":
        return ref - flo
    if pref == "":
        return ref_cov.abs() - flo_cov.abs()       # whole-locus: bpmean of the log2 metric
    # partition coverage: pooled is a linear obs/exp ratio -> take |log2|, guard ratio>0
    to_l2 = lambda c: pl.when(c > 0).then(c.log(2).abs()).otherwise(None)
    return to_l2(ref_cov) - to_l2(flo_cov)


for axis, s3, fl, kind in AXES:
    tbl = tbl.with_columns(
        improvement("", s3, fl, kind).alias(f"improvement_{axis}"),
        improvement("_exon", s3, fl, kind).alias(f"improvement_{axis}_exon"),
        improvement("_intron", s3, fl, kind).alias(f"improvement_{axis}_intron"),
    )

out = f"{OUT_DIR}/{ASM}.gene_improvement.tsv"
tbl.write_csv(out, separator="\t")
print(f"[{ASM}] wrote {tbl.height:,} genes (locus + exon + intron, 3 axes) -> {out}",
      flush=True)

# quick look: leakage, exon vs intron, protein-coding
r = (tbl.filter((pl.col("gene_type") == "protein_coding")
                & pl.col("improvement_leakage_exon").is_not_null())
        .sort("improvement_leakage_exon", descending=True))
print(f"[{ASM}] top 10 protein-coding by EXON leakage improvement (exon vs intron):")
for x in r.head(10).iter_rows(named=True):
    intr = x["improvement_leakage_intron"]
    print(f"    {x['feature_id']:<14} exon {x['improvement_leakage_exon']:+.3f}  "
          f"intron {intr if intr is None else f'{intr:+.3f}'}")
