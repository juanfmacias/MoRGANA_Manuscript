"""Two ways of reading the ClinVar -> gene/cCRE -> OMIM network (Juan, 2026-09-12: "I'd like to look at
this both ways"), plus their intersection, as compact tables derived from the net_* files:

  recurrence   distorted by cohort recurrence: >= 24 of the 464 lattice haplotypes non-simple (~5%; an
               absolute count so thinly covered bins cannot pass on a fraction)
  dst          significantly ancestry-differentiated: presence D_ST on is_distorted, BH q < 0.05 (456 haplotypes)
  both         intervals satisfying both

For each view: funnel row, per-gene table (genes carrying non-benign variants on the view's bins, with
tier counts, OMIM, per-gene D_ST), per-region table (see below), per-cCRE->gene table (links from cCREs that hold a variant on a passing bin) and the variant list.
Nothing is recomputed; these are filters and roll-ups of net_intervals / net_variants / net_variant_gene /
net_variant_ccre / net_ccre_gene / net_regions.
TWO DIFFERENT GRANULARITIES CARRY THE WORD "REGION", AND THEY ARE NOT THE SAME THING:
  regions.tsv rows  a UNIVERSE region (maximal run of bins with >= 1 non-simple haplotype, assigned once in
                    dst_clinvar_network.py before any view filter) that has >= 1 qualifying bin AND >= 1
                    non-benign ClinVar record on a qualifying bin. Its `n_bins` is the region's FULL universe
                    extent, so it exceeds the view's bin count; `n_bins_passing` is the qualifying subset.
  n_runs (summary)  maximal runs of QUALIFYING bins -- the clustering of the filtered set itself. This is NOT
                    the row count of regions.tsv and the two differ several-fold.
The old `n_regions` summary column counted universe regions TOUCHED by a qualifying bin and is gone; see n_runs.
EMITS <net>/views/<view>/{funnel,genes,regions,ccre_genes,variants}.tsv and <net>/views/views_summary.tsv
Usage: dst_clinvar_network_views.py [--min-hap 24] [--q 0.05]
"""
import os
import sys

import polars as pl

from agg_helpers import n_runs

NET = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network"
MIN_HAP = int(sys.argv[sys.argv.index("--min-hap") + 1]) if "--min-hap" in sys.argv else 24
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
KEY = ["contig", "bin_start"]


def tsv(name, **kw):
    p = f"{NET}/{name}.tsv.gz" if os.path.exists(f"{NET}/{name}.tsv.gz") else f"{NET}/{name}.tsv"
    return pl.read_csv(p, separator="\t", infer_schema_length=10000, **kw)


uni = tsv("net_intervals", schema_overrides={"contig": pl.Utf8})
v = tsv("net_variants", schema_overrides={"contig": pl.Utf8, "rec_id": pl.Utf8, "variation_id": pl.Utf8, "rs": pl.Utf8})
vg = tsv("net_variant_gene", schema_overrides={"rec_id": pl.Utf8})
vc = tsv("net_variant_ccre", schema_overrides={"rec_id": pl.Utf8})
cg = tsv("net_ccre_gene")
regions = tsv("net_regions", schema_overrides={"contig": pl.Utf8})
uni = uni.with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple"))


VIEWS = {
    "recurrence": pl.col("n_nonsimple") >= MIN_HAP,
    "dst": pl.col("q_presence.is_distorted") < Q,
    "both": (pl.col("n_nonsimple") >= MIN_HAP) & (pl.col("q_presence.is_distorted") < Q),
}
summary = []
for name, expr in VIEWS.items():
    out = f"{NET}/views/{name}"
    os.makedirs(out, exist_ok=True)
    bins = uni.filter(expr)
    vv = v.join(bins.select(KEY), on=KEY, how="semi")
    ids = vv.select("rec_id")
    g = vg.join(ids, on="rec_id", how="semi").join(vv.select("rec_id", "tier"), on="rec_id", how="left", suffix="_v")
    g = g.with_columns(pl.coalesce([pl.col("tier"), pl.col("tier_v")]).alias("tier")).drop("tier_v") if "tier_v" in g.columns else g
    c = vc.join(ids, on="rec_id", how="semi")
    links = cg.join(c.select("ccre_id").unique(), on="ccre_id", how="semi")
    genes = (g.group_by("gene_id", "gene_name", "gene_type", "omim_morbid_strict", "omim_any_phenotype", "omim_mim_numbers", "omim_inheritance")
               .agg(pl.len().alias("n_variants"), (pl.col("tier") == "PLP").sum().alias("n_PLP"), (pl.col("tier") == "VUS").sum().alias("n_VUS"),
                    (pl.col("tier") == "Conflicting").sum().alias("n_Conflicting"), (pl.col("tier") == "Other").sum().alias("n_Other"),
                    *[pl.col(col).first() for col in g.columns if col.startswith("gene_dst") or col == "gene_n_bins_total"],
                    pl.col("omim_phenotypes").first())
               .join(links.group_by("gene_id").agg(pl.len().alias("n_ccres_linked"), pl.col("distance_bp").min().alias("nearest_linked_ccre_bp")), on="gene_id", how="left")
               .with_columns(pl.col("n_ccres_linked").fill_null(0))
               .sort(["n_PLP", "n_variants", "gene_id"], descending=[True, True, False]))
    rb = (bins.group_by("region_id").agg(pl.len().alias("n_bins_passing"), pl.col("n_nonsimple").max().alias("n_nonsimple_max"),
                                          pl.col("frac_nonsimple").max().alias("frac_nonsimple_max"), pl.col("breadth").max().alias("breadth_max"),
                                          pl.col("q_presence.is_distorted").min().alias("q_presence.is_distorted_min"),
                                          pl.col("dst_presence.is_distorted").max().alias("dst_presence.is_distorted_max")))
    rv = (vv.group_by("region_id").agg(pl.len().alias("n_variants_passing"), (pl.col("tier") == "PLP").sum().alias("n_PLP_passing"))
            .join(g.join(vv.select("rec_id", "region_id"), on="rec_id").group_by("region_id")
                    .agg(pl.col("gene_name").unique().sort().str.join(",").alias("genes_passing"),
                         pl.col("gene_name").filter(pl.col("omim_morbid_strict")).unique().sort().str.join(",").alias("omim_morbid_genes_passing")), on="region_id", how="left"))
    reg = (regions.select("region_id", "contig", "start", "end", "n_bins", "recurrence_class_mode", "dominant_motif_mode")
                  .join(rb, on="region_id", how="inner").join(rv, on="region_id", how="inner").sort(["n_PLP_passing", "n_variants_passing", "region_id"], descending=[True, True, False]))
    fun = dict(view=name, definition={"recurrence": f"n_nonsimple >= {MIN_HAP}", "dst": f"q_presence.is_distorted < {Q}", "both": f"n_nonsimple >= {MIN_HAP} and q < {Q}"}[name],
               n_bins=bins.height, **n_runs(bins), n_variants=vv.height, n_PLP=(vv["tier"] == "PLP").sum(),
               n_VUS=(vv["tier"] == "VUS").sum(), n_var_in_gene=g["rec_id"].n_unique(), n_genes=genes.height, n_genes_protein_coding=(genes["gene_type"] == "protein_coding").sum(),
               n_genes_omim_morbid=int(genes["omim_morbid_strict"].sum()), n_PLP_in_omim_morbid_gene=g.filter(pl.col("omim_morbid_strict") & (pl.col("tier") == "PLP"))["rec_id"].n_unique(),
               n_var_in_ccre=c["rec_id"].n_unique(), n_ccres=c["ccre_id"].n_unique(), n_ccres_linked=links["ccre_id"].n_unique(), n_ccre_linked_genes=links["gene_id"].n_unique(),
               n_ccre_linked_genes_omim_morbid=links.filter(pl.col("omim_morbid_strict"))["gene_id"].n_unique(),
               top_omim_genes_by_PLP="; ".join(f"{r['gene_name']} {r['n_PLP']}" for r in genes.filter(pl.col("omim_morbid_strict")).head(15).iter_rows(named=True)))
    summary.append(fun)
    pl.DataFrame([fun]).write_csv(f"{out}/funnel.tsv", separator="\t")
    genes.write_csv(f"{out}/genes.tsv", separator="\t")
    reg.write_csv(f"{out}/regions.tsv", separator="\t")
    links.sort(["ccre_id", "distance_bp", "gene_id"]).write_csv(f"{out}/ccre_genes.tsv", separator="\t")
    vv.sort(["contig", "pos", "rec_id"]).write_csv(f"{out}/variants.tsv", separator="\t")
    print(f"[{name}] bins {bins.height:,} runs {n_runs(bins)['n_runs']:,} variants {vv.height:,} (PLP {(vv['tier']=='PLP').sum():,}) "
          f"genes {genes.height:,} OMIM morbid {int(genes['omim_morbid_strict'].sum()):,} cCREs {c['ccre_id'].n_unique():,} -> linked genes {links['gene_id'].n_unique():,}", flush=True)
pl.DataFrame(summary).write_csv(f"{NET}/views/views_summary.tsv", separator="\t")
with pl.Config(tbl_rows=10, tbl_width_chars=260, fmt_str_lengths=200):
    print(pl.DataFrame(summary).drop("top_omim_genes_by_PLP"))
    for s in summary:
        print(f"\n{s['view']}: {s['top_omim_genes_by_PLP']}")
