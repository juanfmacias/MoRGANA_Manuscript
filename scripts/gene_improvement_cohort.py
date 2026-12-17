"""Consensus across the 12 assemblies, split by locus / exon / intron.

For each gene and axis, average the improvement across the assemblies where that
partition cleared its confidence gate (whole-locus: >=3 ref bins; exon/intron: the driver
already nulled partitions under the bp gate, so a non-null value = it cleared). A gene
that recurs with positive EXON improvement is one whose CODING sequence a personal
reference rescues, separable from intron/locus-only mappability.
"""
import glob
import os
import sys

import polars as pl

# argv: [analysis_dir] -- defaults to the SMHT short-read cohort so old invocations still
# work. Parameterised 2026-08-07: a driver that can only point at one cohort is a driver
# every new cohort has to hand-edit, and a hand-edited driver is one that gets skipped.
D = sys.argv[1] if len(sys.argv) > 1 else "/scratch/twlab/Juan/GOSSAMER_Data/all_donors/analysis"
AXES = ["leakage", "contamination", "coverage"]
PARTS = ["", "_exon", "_intron"]        # "" = whole locus
MINBINS = {"leakage": "ref_align_source_leakage__n_bins",
           "contamination": "ref_align_sink_contamination__n_bins",
           "coverage": "ref_align_coverage_imbalance__n_bins"}

frames = []
for path in sorted(glob.glob(f"{D}/*.gene_improvement.tsv")):
    asm = os.path.basename(path).split(".")[0]
    if asm == "cohort":
        continue
    df = pl.read_csv(path, separator="\t", infer_schema_length=5000)
    keep = ["feature_id", "gene_type"] + list(MINBINS.values())
    for a in AXES:
        keep += [f"improvement_{a}{p}" for p in PARTS]
    frames.append(df.select([c for c in keep if c in df.columns])
                    .with_columns(pl.lit(asm).alias("assembly")))

allg = pl.concat(frames, how="diagonal_relaxed")
n_asm = allg["assembly"].n_unique()
print(f"{allg.height:,} gene-assembly rows across {n_asm} assemblies")

aggs = [pl.col("gene_type").drop_nulls().first().alias("gene_type")]
for a in AXES:
    for p in PARTS:
        col = f"improvement_{a}{p}"
        # whole-locus gate: >=3 ref bins; partitions: non-null (driver applied the bp gate)
        valid = (pl.col(MINBINS[a]) >= 3) if p == "" else pl.col(col).is_not_null()
        label = f"{a}{p}"
        aggs += [
            pl.col(col).filter(valid).mean().alias(f"improvement_{label}_mean"),
            (valid & pl.col(col).is_not_null()).sum().alias(f"n_assemblies_{label}"),
        ]
cohort = allg.group_by("feature_id").agg(aggs)

out = f"{D}/cohort.gene_improvement.tsv"
cohort.write_csv(out, separator="\t")
print(f"wrote {cohort.height:,} genes -> {out}")

# exon vs intron contrast per axis: genes whose CODING is rescued more than their introns
for a in AXES:
    ranked = (cohort.filter((pl.col(f"n_assemblies_{a}_exon") >= 6)
                            & (pl.col("gene_type") == "protein_coding")
                            & pl.col(f"improvement_{a}_exon_mean").is_not_null())
                    .with_columns((pl.col(f"improvement_{a}_exon_mean")
                                   - pl.col(f"improvement_{a}_intron_mean").fill_null(0))
                                  .alias("exon_minus_intron"))
                    .sort(f"improvement_{a}_exon_mean", descending=True))
    print(f"\n== top 12 protein-coding by EXON {a.upper()} improvement "
          f"(exon | intron | exon-intron) ==")
    for r in ranked.head(12).iter_rows(named=True):
        ex = r[f"improvement_{a}_exon_mean"]
        it = r[f"improvement_{a}_intron_mean"]
        it_s = "  null " if it is None else f"{it:+.3f}"
        print(f"    {r['feature_id']:<14} {ex:+.3f} | {it_s} | {r['exon_minus_intron']:+.3f}"
              f"   (exon in {r[f'n_assemblies_{a}_exon']}/{n_asm})")
