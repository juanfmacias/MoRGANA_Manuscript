"""Which ClinVar P/LP variants sit in distorted intervals, and how much does the interval size change the answer?

Juan, 2026-09-18: "I want to know what ClinVar LP/P variants are in distorted regions at the 250bp interval size".

The bin-size sweep showed the flagged footprint is nearly grid-independent (159.7 -> 155.3 Mb from 1 kb to 250 bp)
while WHERE it sits gets sharper. This is the consequence that matters clinically: at 1 kb, "this variant is in a
distorted interval" can mean the distortion is 900 bp away from the variant. Re-binning the same ClinVar records
against the same haplotype at two grids says how often that happens.

SCOPE, and it is narrower than the Figure 7 work: ONE haplotype, HG002_mat, not the 464-haplotype cohort. A bin is
"distorted" here if HG002_mat's own reference-track motif is not `simple` -- no recurrence, no D_ST, no ancestry
claim. "Distorted in this haplotype" and "recurrently distorted across the cohort" are different statements.

EMITS into <out>/:
  clinvar_at_bin.summary.tsv    bin x sig_class x motif_family: how many records, and of them how many P/LP
  clinvar_at_bin.plp.tsv        every P/LP record in a distorted bin at the FINE grid, with the bin's motif and
                                its leakage / contamination / coverage, plus what the COARSE grid called it
  clinvar_at_bin.flips.tsv      the disagreement, per sig_class: coarse-only (the boundary-inflation false
                                positives), fine-only, and both

Usage: clinvar_at_bin.py <clinvar.dst.parquet> <fine_motifs.parquet> <fine_bin> <coarse_motifs.parquet>
                         <coarse_bin> <out_dir>
"""
import os
import resource
import sys

import polars as pl

CLIN, FINE, FBIN, COARSE, CBIN, OUT = (sys.argv[1], sys.argv[2], int(sys.argv[3]),
                                       sys.argv[4], int(sys.argv[5]), sys.argv[6].rstrip("/"))
os.makedirs(OUT, exist_ok=True)
PLP = ["P", "LP", "P/LP"]

v = (pl.read_parquet(CLIN, columns=["contig", "pos", "variation_id", "ref", "alt", "sig_class", "stars",
                                    "clnrevstat", "clndn", "gene_symbol", "clnvc", "mc"])
       .filter(pl.col("contig").is_in([f"chr{i}" for i in range(1, 23)] + ["chrX"])))
print(f"ClinVar records: {v.height:,}; P/LP {v.filter(pl.col('sig_class').is_in(PLP)).height:,}", flush=True)


def motifs(path, binsz, tag):
    """Reference-track motif calls at one grid, keyed for a join on the variant's bin."""
    m = (pl.read_parquet(path, columns=["coordinate_system", "contig", "start", "motif", "motif_family",
                                        "leakage", "contamination", "coverage_log2", "status"])
           .filter(pl.col("coordinate_system") == "reference")
           .drop("coordinate_system"))
    print(f"  {tag}: {m.height:,} reference bins at {binsz} bp; "
          f"non-simple {m.filter(pl.col('motif') != 'simple').height:,}", flush=True)
    return m.rename({c: f"{c}_{tag}" for c in ("start", "motif", "motif_family", "leakage", "contamination",
                                               "coverage_log2", "status")})


fm, cm = motifs(FINE, FBIN, "fine"), motifs(COARSE, CBIN, "coarse")
# ClinVar positions are 1-based; the bin is (pos-1)//B*B, the same convention every other join in this packet uses
v = v.with_columns(((pl.col("pos") - 1) // FBIN * FBIN).alias("start_fine"),
                   ((pl.col("pos") - 1) // CBIN * CBIN).alias("start_coarse"))
v = (v.join(fm, left_on=["contig", "start_fine"], right_on=["contig", "start_fine"], how="left")
       .join(cm, left_on=["contig", "start_coarse"], right_on=["contig", "start_coarse"], how="left"))
# A variant whose bin has no motif row is OUTSIDE what this haplotype's graph covers -- null, never "simple".
for t in ("fine", "coarse"):
    v = v.with_columns((pl.col(f"motif_{t}").is_not_null() & (pl.col(f"motif_{t}") != "simple")).alias(f"distorted_{t}"),
                       pl.col(f"motif_{t}").is_null().alias(f"unscored_{t}"))
print(f"  records with no motif row: fine {v['unscored_fine'].sum():,}, coarse {v['unscored_coarse'].sum():,}", flush=True)

# ---- summary: how many records of each class land in each motif family, at each grid
rows = []
for tag, binsz in (("fine", FBIN), ("coarse", CBIN)):
    g = (v.group_by("sig_class", f"motif_family_{tag}")
           .agg(pl.len().alias("n_records"),
                pl.col("stars").ge(2).sum().alias("n_two_star_plus"))
           .rename({f"motif_family_{tag}": "motif_family"})
           .with_columns(pl.lit(binsz).alias("bin")))
    rows.append(g)
pl.concat(rows).select("bin", "sig_class", "motif_family", "n_records", "n_two_star_plus") \
  .sort("sig_class", "motif_family", "bin", descending=[False, False, True]) \
  .write_csv(f"{OUT}/clinvar_at_bin.summary.tsv", separator="\t")

# ---- the P/LP list at the fine grid
plp = (v.filter(pl.col("sig_class").is_in(PLP) & pl.col("distorted_fine"))
         .select("contig", "pos", "variation_id", "ref", "alt", "sig_class", "stars", "gene_symbol", "clnvc",
                 "clndn", "mc",
                 pl.col("start_fine").alias("bin_fine"), "motif_fine", "motif_family_fine",
                 "leakage_fine", "contamination_fine", "coverage_log2_fine", "status_fine",
                 pl.col("start_coarse").alias("bin_coarse"), "motif_coarse", "motif_family_coarse",
                 "leakage_coarse", "contamination_coarse")
         .sort(["contig", "pos"]))
plp.write_csv(f"{OUT}/clinvar_at_bin.plp.tsv", separator="\t")

# ---- the disagreement, which is the whole point
flips = (v.group_by("sig_class")
           .agg(pl.len().alias("n_records"),
                (pl.col("distorted_fine") & pl.col("distorted_coarse")).sum().alias("both"),
                (pl.col("distorted_coarse") & ~pl.col("distorted_fine")).sum().alias("coarse_only"),
                (pl.col("distorted_fine") & ~pl.col("distorted_coarse")).sum().alias("fine_only"),
                pl.col("distorted_fine").sum().alias("distorted_fine"),
                pl.col("distorted_coarse").sum().alias("distorted_coarse"))
           .with_columns((pl.col("distorted_coarse") / pl.col("n_records")).alias("frac_coarse"),
                         (pl.col("distorted_fine") / pl.col("n_records")).alias("frac_fine"))
           .sort("n_records", descending=True))
flips.write_csv(f"{OUT}/clinvar_at_bin.flips.tsv", separator="\t")

with pl.Config(tbl_rows=40, tbl_width_chars=210, float_precision=4):
    print(f"\n=== distorted at {FBIN} bp vs {CBIN} bp, by clinical class (HG002_mat only) ===")
    print(flips.select("sig_class", "n_records", "distorted_coarse", "distorted_fine", "both", "coarse_only",
                       "fine_only", "frac_coarse", "frac_fine"))
    print(f"\n=== P/LP in a distorted {FBIN} bp bin: {plp.height:,} records ===")
    print(plp.group_by("motif_fine").agg(pl.len().alias("n"), pl.col("gene_symbol").n_unique().alias("n_genes"))
             .sort("n", descending=True))
    print(plp.filter(pl.col("stars") >= 2).head(25)
             .select("contig", "pos", "gene_symbol", "sig_class", "stars", "motif_fine", "leakage_fine",
                     "contamination_fine", "motif_coarse"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB (decimal); "
      f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GiB")
print(f"-> {OUT}/clinvar_at_bin.{{summary,plp,flips}}.tsv")
