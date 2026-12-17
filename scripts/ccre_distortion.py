"""Per-cCRE distortion metrics, and the class comparison that follows.

Source: ENCODE SCREEN cCREs, Juan's copies dated 2026-05-23, the same three files the
MoRGANA poster used (element counts match `ccre_distortion.6donors.tsv` exactly: PLS
47,532 / pELS 249,464). Provenance recorded in
/scratch/twlab/Juan/MoRGANA_Data/SMaHT/clinical_positions/Annotations/PROVENANCE.txt. Not reconstructed here.

RESOLUTION CAVEAT, and it is fundamental. cCREs are 150-350 bp (median 320 for PLS) --
every one is smaller than a 1 kb bin. So an element does not average over bins the way a
gene does; it INHERITS the value of the bin containing it. Roughly 1.5 elements share
each occupied bin, so elements in the same bin carry identical values and tie when
ranked. Effective resolution is the 1 kb neighbourhood, not the element, and rebinning
cannot fix it: MoRGANA established 1 kb as the floor (below fragment length the
expected-vs-observed correlation collapses to 0.02).

What survives that caveat is the CLASS comparison -- are promoters more distorted than
enhancers -- which is an aggregate over tens of thousands of elements.
"""
import sys

import polars as pl

from gossamer import features as F

ANN_DIR = "/scratch/twlab/Juan/GOSSAMER_Data/all_donors"
CCRE_DIR = "/ref/twlab/data/Common_References/GRCh38_Annotations"
CLASSES = ["PLS", "pELS", "dELS"]
BIN = 1000

asm = sys.argv[1] if len(sys.argv) > 1 else "SMHT001_hap1"
out = sys.argv[2] if len(sys.argv) > 2 else f"{ANN_DIR}/{asm}.ccre.distortion.tsv"

ann = pl.read_parquet(f"{ANN_DIR}/{asm}.annotations.parquet")
mot = pl.read_parquet(f"{ANN_DIR}/{asm}.motifs.parquet")

tables = []
for cls in CLASSES:
    feats = F.read_bed(f"{CCRE_DIR}/Sorted.ENCODE_CCRE_{cls}.bed.gz")
    t = F.annotate_features(feats, ann, bin_size=BIN, coordinate="reference")
    t = F.add_motif_composition(t, feats, mot, bin_size=BIN, coordinate="reference")
    t = t.with_columns(pl.lit(cls).alias("ccre_class"))
    print(f"{cls:5s} {feats.height:>9,} elements -> {t.height:>9,} annotated", flush=True)
    tables.append(t)

# align columns across classes (a rare motif may be absent from one class)
cols = sorted(set().union(*[set(t.columns) for t in tables]))
tables = [t.with_columns([pl.lit(None, dtype=pl.Float64).alias(c)
                          for c in cols if c not in t.columns]).select(cols)
          for t in tables]
tab = pl.concat(tables, how="vertical").sort(["chrom", "start"])
tab.write_csv(out, separator="\t")
print(f"\nwrote {tab.height:,} cCREs x {tab.width} columns -> {out}")

C = "ref_align_sink_contamination__pooled"
V = "ref_align_coverage_imbalance__bpmean"
print("\n=== distortion by cCRE class ===")
summ = (tab.group_by("ccre_class")
           .agg(pl.len().alias("n"),
                pl.col(C).median().round(4).alias("contam_median"),
                pl.col(C).mean().round(4).alias("contam_mean"),
                (pl.col(C) >= 0.3).mean().round(4).alias("frac_contam_ge_0.3"),
                pl.col(V).abs().median().round(4).alias("abs_cov_median"),
                (pl.col("dominant_motif") != "simple").mean().round(4).alias("frac_not_simple"),
                (pl.col("n_status_flagged") > 0).mean().round(4).alias("frac_status_flagged"))
           .sort("n"))
with pl.Config(tbl_width_chars=200, tbl_hide_dataframe_shape=True):
    print(summ)

print("\n=== dominant motif composition by class (%) ===")
comp = (tab.group_by("ccre_class", "dominant_motif").agg(pl.len().alias("n"))
           .with_columns((pl.col("n") * 100 / pl.col("n").sum().over("ccre_class"))
                         .round(2).alias("pct"))
           .sort("ccre_class", "n", descending=[False, True]))
with pl.Config(tbl_rows=30, tbl_hide_dataframe_shape=True):
    print(comp)
