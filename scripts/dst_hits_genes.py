"""Genes under the significant D_ST runs: which GENCODE gene bodies overlap the runs a permutation
null called (q < Q), with the run's statistics carried to the gene so the table can be sorted
by either strength (max D_ST) or evidence (min q) -- and by n_hap, because the largest D_ST
values sit in sparse strata (few haplotypes ancestry-called), where a variance ratio is noisy.

Juan, 2026-09-09: "can you tell me some interesting genes that show a high presence DST?"

Gene bodies (feature="gene", whole locus incl. introns) by gene_name with gene_id/gene_type
carried, via gossamer.features.read_gtf -- the same reader and GTF the packet's per-element
gene tables use. Intersection is interval overlap between the run [start, end) and the gene
body; a run overlapping several genes is credited to each, and a gene under several runs is
one row with the runs aggregated. No biology is inferred here: this is the join, sorted.

EMITS  <out>.genes.tsv   one row per gene:
         gene_name gene_id gene_type chrom gene_start gene_end gene_bp
         n_runs n_sig_bins longest_run_bins best_q at_floor max_dst n_hap_at_max
         outlier_cluster outlier_dir outlier_gap   (from the run with max_dst)
       <out>.run_gene.tsv   the run x gene long table behind it

Usage: dst_hits_genes.py <hits.all_runs.tsv> <gencode.gtf(.gz)> <out_prefix> [--q 0.05]
"""
import sys

import polars as pl

sys.path.insert(0, "/scratch/twlab/Juan/GOSSAMER/src")
from gossamer import features as F  # noqa: E402

HITS, GTF, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05

runs = pl.read_csv(HITS, separator="\t").filter(pl.col("min_q") < Q)
runs = runs.with_row_index("run_id")
print(f"{runs.height:,} runs with min_q < {Q} in {HITS}", flush=True)

genes = F.read_gtf(GTF, feature="gene", group_by="gene_name")
genes = genes.rename({"chrom": "contig", "start": "gene_start", "end": "gene_end",
                      "feature_id": "gene_name"})
print(f"{genes.height:,} gene bodies from {GTF}", flush=True)

# interval overlap via the 1 kb grid, not a per-contig cross join (46741983: 22k runs x 5k genes
# per contig blew 16 GB). Runs are 1 kb-aligned; genes are exploded to the bins they touch.
BIN = 1000
rb = (runs.with_columns(pl.int_ranges(pl.col("start"), pl.col("end"), BIN).alias("bin"))
          .explode("bin").select("run_id", "contig", "bin"))
gb = (genes.with_columns(pl.int_ranges((pl.col("gene_start") // BIN) * BIN, pl.col("gene_end"), BIN).alias("bin"))
           .explode("bin").select("gene_name", "contig", "bin"))
pairs = rb.join(gb, on=["contig", "bin"], how="inner").select("run_id", "gene_name").unique()
rg = pairs.join(runs, on="run_id", how="left").join(genes, on=["gene_name", "contig"], how="left")
print(f"{rg.height:,} (run, gene) overlaps; {rg['run_id'].n_unique():,} runs touch a gene, "
      f"{runs.height - rg['run_id'].n_unique():,} are intergenic", flush=True)
rg = rg.with_columns((pl.col("gene_end") - pl.col("gene_start")).alias("gene_bp"))

keep = [c for c in ("gene_id", "gene_type") if c in rg.columns]
best = (rg.sort(["gene_name", "max_dst"], descending=[False, True])
          .group_by("gene_name", maintain_order=True)
          .agg(pl.first(*keep), pl.first("contig").alias("chrom"), pl.first("gene_start"),
               pl.first("gene_end"), pl.first("gene_bp"),
               pl.len().alias("n_runs"), pl.col("len_bins").sum().alias("n_sig_bins"),
               pl.col("len_bins").max().alias("longest_run_bins"),
               pl.col("min_q").min().alias("best_q"), pl.col("floor_q").any().alias("at_floor"),
               pl.first("max_dst"), pl.first("n_hap").alias("n_hap_at_max"),
               pl.first("outlier_cluster"), pl.first("outlier_dir"), pl.first("outlier_gap")))
best = best.sort(["best_q", "max_dst"], descending=[False, True])
best.write_csv(f"{OUT}.genes.tsv", separator="\t")
rg.select("run_id", "contig", "start", "end", "len_bins", "min_q", "floor_q", "max_dst", "n_hap",
          "outlier_cluster", "outlier_dir", "outlier_gap", "gene_name", *keep, "gene_start",
          "gene_end").sort(["contig", "start", "gene_name"]).write_csv(f"{OUT}.run_gene.tsv", separator="\t")
print(f"-> {OUT}.genes.tsv   {best.height:,} genes")
print(f"-> {OUT}.run_gene.tsv")

pl.Config.set_tbl_rows(40); pl.Config.set_tbl_width_chars(200); pl.Config.set_fmt_str_lengths(28)
print(f"\nn_hap at the max-D_ST run, over genes: "
      f"{best['n_hap_at_max'].quantile(0.1):.0f} (p10) {best['n_hap_at_max'].median():.0f} (p50) "
      f"{best['n_hap_at_max'].quantile(0.9):.0f} (p90)")
print(f"gene_type counts: {best.group_by('gene_type').len().sort('len', descending=True).head(6).to_dicts()}"
      if "gene_type" in best.columns else "")
cols = ["gene_name", "gene_type", "chrom", "gene_start", "n_runs", "n_sig_bins", "longest_run_bins",
        "best_q", "max_dst", "n_hap_at_max", "outlier_cluster", "outlier_dir"]
cols = [c for c in cols if c in best.columns]
print("\nTOP 25 by max D_ST (any n_hap -- sparse strata float to the top):")
print(best.sort("max_dst", descending=True).select(cols).head(25))
med = float(runs["n_hap"].median())
print(f"\nTOP 25 by max D_ST among genes whose max run has n_hap >= {med:.0f} (the run median):")
print(best.filter(pl.col("n_hap_at_max") >= med).sort("max_dst", descending=True).select(cols).head(25))
print("\nTOP 25 by evidence (best_q, then n_sig_bins):")
print(best.sort(["best_q", "n_sig_bins"], descending=[False, True]).select(cols).head(25))
print("\nTOP 25 by extent (n_sig_bins):")
print(best.sort("n_sig_bins", descending=True).select(cols).head(25))
