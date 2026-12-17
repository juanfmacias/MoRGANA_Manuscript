"""The ancestry-differentiated OMIM cases (Juan, 2026-09-12: "I'd like to know the ancestry differentiated
OMIM cases to think about"): one row per OMIM morbid gene reached, in the D_ST view of the ClinVar network
(non-benign ClinVar records on bins whose presence D_ST on is_distorted has BH q < 0.05), with

  what sits there     n_variants, n_PLP, n_VUS, n_Conflicting, n_Other on those bins inside the gene body;
                      n_bins = distinct significant bins carrying them; regions
  how differentiated  q_min, dst_presence.is_distorted max, and the per-pCLAI-cluster %distorted averaged over
                      those bins (distinct bins, so a bin dense in ClinVar submissions does not vote twice);
                      top cluster, runner-up, gap = top - min; direction string
  how common          frac_hap_distorted max (D_ST arm, 456), n_nonsimple max (cohort, 464), recurrence class
  the disease         OMIM phenotypes and inheritance (genemap2), gene type, per-gene D_ST (bp-weighted mean)

and the same for OMIM morbid genes reached only through a cCRE (variant in a PLS/pELS/dELS on a significant
bin, gene within the class threshold), with the cCRE class and distance.
Clusters are named by pCLAI centroid, as everywhere in this analysis; no ancestry label is assigned.

SPOT-CHECK columns (Juan, 2026-09-12: "include that info in the table, so I can do spot checks"): every gene row
carries the numbers both thresholds were applied to and the coordinates to look them up --
  sig_bins                  the significant bins as contig:start (1 kb, GRCh38), comma-joined
  n_hap / n_hap_distorted_* haplotypes scored and distorted in the D_ST arm (456; min/max over the gene's bins)
  n_nonsimple_min/max       lattice haplotypes non-simple in the cohort table (464) -- the recurrence count the
                            `both` view's floor (>= 24) is applied to; all_bins_pass_floor_dst_arm says whether the
                            D_ST arm's own count also clears 24 on every bin (it can sit a few below the cohort's)
  cluster_counts_top_bin    per-cluster k/n (distorted / scored) at the gene's most differentiated bin
  plp_variation_ids         ClinVar VariationIDs of the P/LP records on those bins
and omim_cases_bins.tsv is the same thing one row per gene x significant bin, with per-cluster k and n as
columns, so a gene can be checked bin by bin against the cohort tables.
EMITS <net>/views/<view>/omim_cases.tsv, omim_cases_via_ccre.tsv, omim_cases_bins.tsv
Usage: dst_clinvar_omim_cases.py [both|dst]     default both: the q < 0.05 test alone flags bins with 2-5 distorted haplotypes
       (CLCNKB: 3 of 451, all in one cluster, q 0.028), which is not a population statement; the count floor
       (>= 24 distorted haplotypes, Juan 2026-09-12) makes "ancestry-differentiated" mean what it says
"""
import os
import sys

import polars as pl

from agg_helpers import modal, runs_by_group

NET = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/clinvar/network"
VIEW = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "both"   # which view: both (q < 0.05 AND >= 24 distorted haplotypes) or dst (q alone)
V = f"{NET}/views/{VIEW}"
KEY = ["contig", "bin_start"]
LABELS = ["c-1.743_0.207", "c0.445_-1.314", "c0.477_-0.507", "c0.695_0.907"]
PCT = [f"pct_distorted.{l}" for l in LABELS]
KCOL = [f"k.{l}" for l in LABELS]          # haplotypes DISTORTED per cluster at the bin (D_ST arm)
NCOL = [f"n.{l}" for l in LABELS]          # haplotypes SCORED per cluster at the bin
PCTTAB = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis/cohort.pct_by_cluster.parquet"   # per bin x cluster: n_hap n_distorted
Q_MAX, FLOOR = 0.05, 24                     # the two thresholds of the `both` view, restated on every row
# FLOOR is the RECURRENCE threshold as the views script applies it: n_nonsimple >= 24 in the cohort table (464 lattice
# haplotypes, Juan's ~5%). The D_ST arm counts distorted haplotypes over its own universe (456, autosomes, min-group 3),
# so its count can sit a few below the cohort's on the same bin; it is carried as n_hap_distorted / passes_floor_dst_arm
# for the spot check, and is NOT the view's definition.


def tsv(path, **kw):
    p = path + ".gz" if os.path.exists(path + ".gz") else path
    return pl.read_csv(p, separator="\t", infer_schema_length=10000, **kw)


vv = tsv(f"{V}/variants.tsv", schema_overrides={"contig": pl.Utf8, "rec_id": pl.Utf8, "variation_id": pl.Utf8, "rs": pl.Utf8})
uni = tsv(f"{NET}/net_intervals.tsv", schema_overrides={"contig": pl.Utf8}).select(
    KEY + PCT + ["n_assemblies", "n_simple", "recurrence_class", "dominant_motif", "n_hap", "region_id", "bin_end"])
uni = uni.with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple"))
# per-cluster COUNTS (k distorted of n scored), from the table the pct columns were derived from
kn = (pl.read_parquet(PCTTAB, columns=["contig", "start", "label", "n_hap", "n_distorted"])
        .rename({"start": "bin_start"}).filter(pl.col("label").is_in(LABELS)))
kd = kn.pivot(values="n_distorted", index=KEY, on="label", aggregate_function="first").rename({l: f"k.{l}" for l in LABELS})
kh = kn.pivot(values="n_hap", index=KEY, on="label", aggregate_function="first").rename({l: f"n.{l}" for l in LABELS})
kn = kd.join(kh, on=KEY, how="inner")
assert set(KCOL + NCOL) <= set(kn.columns), kn.columns
uni = uni.join(kn, on=KEY, how="left")
# pct recomputed from the counts must equal the pct carried by the network table (same source, 1e-9)
chk = uni.filter(pl.col(KCOL[0]).is_not_null())
for k, n, p in zip(KCOL, NCOL, PCT):
    bad = chk.filter(((pl.col(k) / pl.col(n)) - pl.col(p)).abs() > 1e-9).height
    assert bad == 0, f"{p}: {bad} bins where k/n != pct"
vg = tsv(f"{NET}/net_variant_gene.tsv", schema_overrides={"rec_id": pl.Utf8})
cg = tsv(f"{V}/ccre_genes.tsv")
vc = tsv(f"{NET}/net_variant_ccre.tsv", schema_overrides={"rec_id": pl.Utf8})
genes = tsv(f"{V}/genes.tsv")

# per-bin cluster pattern (distinct bins)
bins = (vv.select(KEY).unique().join(uni, on=KEY, how="left")
          .join(vv.group_by(KEY).agg(pl.col("q_presence.is_distorted").first(), pl.col("dst_presence.is_distorted").first(),
                                     pl.col("frac_hap_distorted").first()), on=KEY, how="left"))
top = pl.concat_list([pl.col(c) for c in PCT]).list.arg_max()
bins = bins.with_columns(pl.max_horizontal(PCT).alias("pct_top"), pl.min_horizontal(PCT).alias("pct_min"),
                         top.alias("_i")).with_columns(
    pl.col("_i").replace_strict({i: l for i, l in enumerate(LABELS)}, return_dtype=pl.Utf8).alias("top_cluster")).drop("_i")
# distorted haplotypes in the D_ST arm = frac x n scored (frac is k/n exactly, so the rounding is a no-op); the
# per-cluster k must sum to it, which ties the two tables together
bins = bins.with_columns((pl.col("frac_hap_distorted") * pl.col("n_hap")).round(0).cast(pl.Int64).alias("n_hap_distorted"))
tie = bins.filter(pl.col(KCOL[0]).is_not_null()).filter(pl.sum_horizontal(KCOL) != pl.col("n_hap_distorted")).height
assert tie == 0, f"{tie} bins where per-cluster k does not sum to n_hap_distorted"
bins = bins.with_columns((pl.col("q_presence.is_distorted") < Q_MAX).alias("passes_q"),
                         (pl.col("n_nonsimple") >= FLOOR).alias("passes_floor"),                  # the view's recurrence threshold (cohort, 464)
                         (pl.col("n_hap_distorted") >= FLOOR).alias("passes_floor_dst_arm"),      # same floor on the D_ST arm's own count (456)
                         pl.concat_str([pl.col("contig"), pl.lit(":"), pl.col("bin_start").cast(pl.Utf8)]).alias("bin_label"))
if VIEW == "both":   # the view IS these two thresholds; a row that fails either is a bug upstream
    off = bins.filter(~(pl.col("passes_q") & pl.col("passes_floor"))).height
    assert off == 0, f"{off} bins in the both view fail q<{Q_MAX} or recurrence floor {FLOOR}"
bins = bins.with_columns(pl.concat_str([pl.concat_str([pl.lit(l + "="), pl.col(k).cast(pl.Utf8), pl.lit("/"), pl.col(n).cast(pl.Utf8)])
                                        for l, k, n in zip(LABELS, KCOL, NCOL)], separator=" ").alias("cluster_counts"))

# variant -> gene edges restricted to the view, OMIM morbid genes only
e = (vg.join(vv.select("rec_id", "variation_id", "contig", "bin_start", "tier", "region_id"), on="rec_id", how="inner")
       .filter(pl.col("omim_morbid_strict")))
e = e.join(bins.drop("region_id"), on=KEY, how="left")


def cases(edges, label):
    g = (edges.group_by("gene_id", "gene_name", "gene_type").agg(
            pl.len().alias("n_variants"), (pl.col("tier") == "PLP").sum().alias("n_PLP"), (pl.col("tier") == "VUS").sum().alias("n_VUS"),
            (pl.col("tier") == "Conflicting").sum().alias("n_Conflicting"), (pl.col("tier") == "Other").sum().alias("n_Other"),
            pl.struct(KEY).n_unique().alias("n_sig_bins"),
            pl.col("q_presence.is_distorted").min().alias("q_min"), pl.col("dst_presence.is_distorted").max().alias("dst_presence_max"),
            pl.col("frac_hap_distorted").max().alias("frac_hap_distorted_max"), pl.col("n_nonsimple").max().alias("n_nonsimple_max"),
            *modal("recurrence_class"),
            pl.col("contig").first().alias("contig"), pl.col("bin_start").min().alias("first_sig_bin"), pl.col("bin_start").max().alias("last_sig_bin"),
            # spot-check columns: the counts the thresholds were applied to, the bins, and the records
            pl.col("n_hap").min().alias("n_hap_min"), pl.col("n_hap").max().alias("n_hap_max"),
            pl.col("n_hap_distorted").min().alias("n_hap_distorted_min"), pl.col("n_hap_distorted").max().alias("n_hap_distorted_max"),
            pl.col("n_nonsimple").min().alias("n_nonsimple_min"), pl.col("n_assemblies").max().alias("n_assemblies"),
            pl.col("passes_q").all().alias("all_bins_pass_q"), pl.col("passes_floor").all().alias("all_bins_pass_floor"),
            pl.col("passes_floor_dst_arm").all().alias("all_bins_pass_floor_dst_arm"),
            pl.col("bin_label").unique().sort().str.join(",").alias("sig_bins"),
            pl.col("rec_id").filter(pl.col("tier") == "PLP").unique().sort().str.join(",").alias("plp_rec_ids"),
            pl.col("variation_id").filter(pl.col("tier") == "PLP").unique().sort().str.join(",").alias("plp_variation_ids"))
           .with_columns(pl.lit(label).alias("reached_via")))
    # per-cluster k/n at the gene's most differentiated bin (max dst_presence; ties -> lowest start)
    tb = (edges.select("gene_id", *KEY, "dst_presence.is_distorted", "cluster_counts", "bin_label").unique(subset=["gene_id", *KEY])
               .sort(["gene_id", "dst_presence.is_distorted", "bin_start"], descending=[False, True, False])
               .group_by("gene_id", maintain_order=True).agg(pl.col("bin_label").first().alias("top_bin"),
                                                             pl.col("cluster_counts").first().alias("cluster_counts_top_bin")))
    g = g.join(tb, on="gene_id", how="left")
    # how the gene's significant bins CLUSTER -- maximal runs of adjacent bins, replacing the old n_regions,
    # which counted universe regions touched and so said nothing about this gene's own footprint
    g = g.join(runs_by_group(edges, "gene_id"), on="gene_id", how="left")
    # cluster pattern over DISTINCT bins of the gene
    b = (edges.select("gene_id", *KEY, *PCT, "pct_top", "pct_min", "top_cluster").unique(subset=["gene_id", *KEY])
              # .round(10) on every f64 mean: polars sums in parallel and float addition is not associative, so
              # the last ULP moves between runs (0.7014558517678199 vs 0.70145585176782). Harmless as a number,
              # fatal for reproducibility -- and top_cluster_by_mean is an arg_max over these, so a last-bit
              # difference can flip a LABEL. Ten decimals is far beyond any precision these fractions carry.
              .group_by("gene_id").agg(*[pl.col(c).mean().round(10).alias(f"mean_{c}") for c in PCT],
                                       *modal("top_cluster", alias="top_cluster_mode"),
                                       (pl.col("pct_top") - pl.col("pct_min")).mean().round(10).alias("mean_cluster_gap"),
                                       (pl.col("pct_top") - pl.col("pct_min")).max().alias("max_cluster_gap")))
    m = pl.concat_list([pl.col(f"mean_{c}") for c in PCT]).list.arg_max()
    b = b.with_columns(m.alias("_i")).with_columns(pl.col("_i").replace_strict({i: l for i, l in enumerate(LABELS)}, return_dtype=pl.Utf8).alias("top_cluster_by_mean")).drop("_i")
    b = b.with_columns(pl.concat_str([pl.lit(l.replace("pct_distorted.", "") + "="), pl.col(f"mean_{c}").round(2).cast(pl.Utf8)]).alias(f"_s{i}") for i, (l, c) in enumerate(zip(LABELS, PCT)))
    b = b.with_columns(pl.concat_str([pl.col(f"_s{i}") for i in range(4)], separator=" ").alias("cluster_pattern")).drop([f"_s{i}" for i in range(4)])
    return (g.join(b, on="gene_id", how="left")
             .join(genes.select("gene_id", "omim_mim_numbers", "omim_inheritance", "omim_phenotypes", *[c for c in genes.columns if c.startswith("gene_dst")]), on="gene_id", how="left")
             .sort(["n_PLP", "n_variants", "gene_id"], descending=[True, True, False]))


def per_bin(edges, label):
    """One row per gene x significant bin: every number a spot check needs, per-cluster k and n as columns."""
    recs = (edges.group_by("gene_id", "gene_name", *KEY).agg(
                pl.len().alias("n_variants"), (pl.col("tier") == "PLP").sum().alias("n_PLP"), (pl.col("tier") == "VUS").sum().alias("n_VUS"),
                (pl.col("tier") == "Conflicting").sum().alias("n_Conflicting"), (pl.col("tier") == "Other").sum().alias("n_Other"),
                pl.col("variation_id").filter(pl.col("tier") == "PLP").unique().sort().str.join(",").alias("plp_variation_ids")))
    b = (edges.select("gene_id", *KEY, "bin_end", "region_id", "n_hap", "n_hap_distorted", "frac_hap_distorted",
                      "dst_presence.is_distorted", "q_presence.is_distorted", "passes_q", "passes_floor", "passes_floor_dst_arm",
                      *KCOL, *NCOL, *PCT, "top_cluster", "pct_top", "pct_min",
                      "n_assemblies", "n_nonsimple", "recurrence_class", "dominant_motif").unique(subset=["gene_id", *KEY]))
    return (recs.join(b, on=["gene_id", *KEY], how="left").with_columns(pl.lit(label).alias("reached_via"))
                .with_columns((pl.col("pct_top") - pl.col("pct_min")).alias("cluster_gap"))
                .sort(["gene_name", "gene_id", "contig", "bin_start"]))


direct = cases(e, "gene_body")
direct.write_csv(f"{V}/omim_cases.tsv", separator="\t")

# reached through a cCRE: variant in a cCRE on a significant bin, gene within threshold, OMIM morbid
ce = (vc.join(vv.select("rec_id", "variation_id", "contig", "bin_start", "tier", "region_id"), on="rec_id", how="inner")
        .join(cg.filter(pl.col("omim_morbid_strict")).select("ccre_id", "gene_id", "gene_name", "gene_type", "distance_bp", "is_nearest_gene"), on="ccre_id", how="inner")
        .join(bins.drop("region_id"), on=KEY, how="left"))
via = cases(ce, "cCRE")
via = via.join(ce.group_by("gene_id").agg(pl.col("ccre_class").unique().sort().str.join(",").alias("ccre_classes"), pl.col("distance_bp").min().alias("min_distance_bp"),
                                          pl.col("is_nearest_gene").any().alias("is_nearest_gene_for_some_ccre"), pl.col("ccre_id").n_unique().alias("n_ccres")), on="gene_id", how="left")
via = via.filter(~pl.col("gene_id").is_in(direct["gene_id"]))   # only genes NOT already reached through their body
via.sort(["n_PLP", "n_variants", "gene_id"], descending=[True, True, False]).write_csv(f"{V}/omim_cases_via_ccre.tsv", separator="\t")

pb = pl.concat([per_bin(e, "gene_body"), per_bin(ce.filter(~pl.col("gene_id").is_in(direct["gene_id"])), "cCRE")], how="diagonal")
pb.write_csv(f"{V}/omim_cases_bins.tsv", separator="\t")
# the per-bin table must reconstruct the gene table's counts exactly
rb = pb.filter(pl.col("reached_via") == "gene_body").group_by("gene_id").agg(pl.col("n_variants").sum(), pl.col("n_PLP").sum(), pl.len().alias("n_sig_bins"))
cmp = direct.select("gene_id", "n_variants", "n_PLP", "n_sig_bins").join(rb, on="gene_id", how="inner", suffix="_pb")
for c in ("n_variants", "n_PLP", "n_sig_bins"):
    assert cmp.filter(pl.col(c) != pl.col(f"{c}_pb")).height == 0, c
assert cmp.height == direct.height, (cmp.height, direct.height)

with pl.Config(tbl_rows=60, tbl_width_chars=260, fmt_str_lengths=90):
    print(f"OMIM morbid genes reached through the gene body on q<0.05 bins: {direct.height}; additionally through a cCRE only: {via.height}")
    print(f"view {VIEW}: thresholds restated per row -> all_bins_pass_q all: {direct['all_bins_pass_q'].all()}, all_bins_pass_floor all: {direct['all_bins_pass_floor'].all()}; "
          f"n_hap_distorted_min over genes: {direct['n_hap_distorted_min'].min()}, n_nonsimple_min over genes: {direct['n_nonsimple_min'].min()}")
    print(f"per-bin table: {pb.height} gene x bin rows ({pb.filter(pl.col('reached_via') == 'gene_body').height} gene_body)")
    marg = pb.filter(~pl.col("passes_floor_dst_arm")).select("gene_name", "reached_via", "contig", "bin_start", "n_hap_distorted", "n_hap", "n_nonsimple", "n_assemblies", "q_presence.is_distorted").sort("gene_name", "bin_start")
    print(f"\n=== bins passing the cohort recurrence floor but with < {FLOOR} distorted haplotypes in the D_ST arm's own count: {marg.height} ===")
    print(marg)
    print("\n=== spot-check view, top 12 by PLP ===")
    print(direct.head(12).select("gene_name", "n_PLP", "sig_bins", "n_hap_distorted_min", "n_hap_distorted_max", "n_hap_max", "n_nonsimple_min", "n_nonsimple_max", "top_bin", "cluster_counts_top_bin"))
    print("\n=== top cluster (by mean %distorted over the gene's significant bins), gene-body cases ===")
    print(direct.group_by("top_cluster_by_mean").agg(pl.len().alias("n_genes"), pl.col("n_PLP").sum().alias("PLP")).sort("n_genes", descending=True))
    print("\n=== gene-body cases, top 45 by PLP ===")
    print(direct.head(45).select("gene_name", "n_PLP", "n_variants", "n_sig_bins", "q_min", "dst_presence_max", "frac_hap_distorted_max", "n_nonsimple_max", "top_cluster_by_mean", "max_cluster_gap", "cluster_pattern", "omim_inheritance"))
    print("\n=== cCRE-only cases, top 20 by PLP ===")
    print(via.head(20).select("gene_name", "n_PLP", "n_variants", "n_ccres", "ccre_classes", "min_distance_bp", "q_min", "top_cluster_by_mean", "max_cluster_gap", "cluster_pattern"))
