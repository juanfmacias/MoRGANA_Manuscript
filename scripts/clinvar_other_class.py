"""Which loci drive the ClinVar "Other" class's excess in D_ST-significant bins.

clinvar_intersect.py reduced CLNSIG to ten classes; "Other" (drug response, risk factor, association,
affects, protective, ...) came out 9-14x over-represented in presence-significant bins on four of the
five metrics. It is a 4,506-record class, so a handful of loci can carry that ratio. This breaks the
class down by raw CLNSIG value, by gene, and by 1 Mb window, counting all records and records whose
bin is significant on ANY presence metric (q_bh < Q), so the excess can be attributed before it is
quoted anywhere.

EMITS <out_dir>/clinvar.<release>.other_class.tsv   per gene: n records, n in a significant bin, by metric
Usage: clinvar_other_class.py <clinvar.<release>.dst.parquet> <out_dir> [--q 0.05]
"""
import os
import re
import sys

import polars as pl

SRC, OUT = sys.argv[1], sys.argv[2].rstrip("/")
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
release = re.search(r"clinvar\.(\d+)\.dst", os.path.basename(SRC)).group(1)
METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance", "is_distorted", "is_strong"]
qcols = [f"q_presence.{m}" for m in METRICS]

t = pl.read_parquet(SRC, columns=["contig", "pos", "gene_symbol", "clnsig", "sig_class", "clnvc"] + qcols)
o = t.filter(pl.col("sig_class") == "Other").with_columns(
    pl.any_horizontal([pl.col(c) < Q for c in qcols]).fill_null(False).alias("sig_any"),
    *[(pl.col(c) < Q).fill_null(False).alias(f"sig.{m}") for c, m in zip(qcols, METRICS)],
    (pl.col("pos") // 1_000_000).alias("mb"))
print(f"ClinVar {release}: {o.height:,} 'Other' records; {o['sig_any'].sum():,} in a bin significant on any presence metric "
      f"({o['sig_any'].mean():.3%}); all-ClinVar any-metric rate "
      f"{t.select(pl.any_horizontal([pl.col(c) < Q for c in qcols]).fill_null(False).mean()).item():.3%}", flush=True)
with pl.Config(tbl_rows=60, tbl_width_chars=200, fmt_str_lengths=60):
    print("\nby raw CLNSIG value:")
    print(o.group_by("clnsig").agg(pl.len().alias("n"), pl.col("sig_any").sum().alias("n_sig")).sort("n", descending=True).head(25))
    g = (o.group_by("gene_symbol").agg(pl.len().alias("n"), pl.col("sig_any").sum().alias("n_sig"),
                                       *[pl.col(f"sig.{m}").sum().alias(f"n_sig.{m}") for m in METRICS],
                                       pl.col("contig").first().alias("contig"), pl.col("pos").min().alias("pos_min"), pl.col("pos").max().alias("pos_max"))
           .with_columns((pl.col("n_sig") / pl.col("n")).alias("frac_sig")).sort("n_sig", descending=True))
    print("\nby gene (top 30 by records in significant bins):")
    print(g.head(30))
    print("\nby 1 Mb window (top 15):")
    print(o.group_by(["contig", "mb"]).agg(pl.len().alias("n"), pl.col("sig_any").sum().alias("n_sig"), pl.col("gene_symbol").unique().head(5).alias("genes"))
           .sort("n_sig", descending=True).head(15))
    print("\nsame for the 'Not provided' class, top 15 genes by n_sig:")
    npv = t.filter(pl.col("sig_class") == "Not provided").with_columns(pl.any_horizontal([pl.col(c) < Q for c in qcols]).fill_null(False).alias("sig_any"))
    print(npv.group_by("gene_symbol").agg(pl.len().alias("n"), pl.col("sig_any").sum().alias("n_sig")).sort("n_sig", descending=True).head(15))
g.write_csv(f"{OUT}/clinvar.{release}.other_class.tsv", separator="\t")
print(f"-> {OUT}/clinvar.{release}.other_class.tsv")
