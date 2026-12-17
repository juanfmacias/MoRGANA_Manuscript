"""cCRE -> gene -> OMIM, starting from the REGULATORY ELEMENT and never from a variant.

Juan, 2026-09-20: "the cCRE angle has to be a different path/procedure. There we are tying cCREs to genes
regardless of variants in the cCREs themselves. The ClinVar angle would only be to inform how pathogenic variation
in a given gene is in general. but the main value really is cCRE to gene to OMIM."

WHY THIS IS A NEW SCRIPT AND NOT A VIEW OF THE OLD ONE. `dst_clinvar_network.py` builds the same three objects
variant-first: it keeps only cCREs that contain a ClinVar record (`cc.filter(ccre_id.is_in(vc.ccre_id))`, 5,596 of
~1.77 M), so its cCRE set is a ClinVar ascertainment sample rather than the regulatory annotation. That made its
`omim_cases_via_ccre` table read as a regulatory finding when every P/LP record in it was a CODING variant of a
neighbouring gene whose body the cCRE overlaps (2026-09-20: TRAF7's 193 are all PKD1's). Starting from the element
removes the variant from the selection entirely.

THE PATH
  1. every SCREEN cCRE (PLS / pELS / dELS), no variant filter
  2. the 1 kb bins it overlaps, and whether those bins are ancestry-differentiated -- q_bh < 0.05 AND cohort
     recurrence n_nonsimple >= 24, the ruled definition
  3. the genes it plausibly acts on, by TSS distance under the class thresholds the network already uses
     (PLS 2 kb, ELS 50 kb)
  4. those genes' OMIM phenotypes

CLINVAR IS AN ANNOTATION ON THE GENE, NOT A FILTER ANYWHERE. Each gene carries its GENOME-WIDE P/LP count -- how
pathogenic variation in that gene is in general -- so a reader can weigh "this gene is heavily curated" against
"this gene's regulatory element is differentiated". It never selects a cCRE, a link or a gene, and it must not be
read as "these P/LP variants are in the element".

EMITS into <out>/:
  ccre_gene_omim.ccres.tsv   one row per DIFFERENTIATED cCRE: class, coords, bins, how many differentiated,
                             max D_ST, min q, max recurrence
  ccre_gene_omim.links.tsv   one row per (differentiated cCRE, gene) link: distance_bp, is_nearest_gene, the
                             cCRE's differentiation, the gene's OMIM status
  ccre_gene_omim.genes.tsv   one row per linked OMIM morbid gene: how many differentiated cCREs point at it, of
                             which classes, nearest distance, best D_ST, the gene's genome-wide ClinVar P/LP
                             count, and whether the gene's OWN body is differentiated (the other path, for
                             contrast)
  ccre_gene_omim.funnel.tsv  the counts at every step, including the denominators

Usage: ccre_gene_omim.py <packet_dir> <out_dir> [--q 0.05] [--floor 24] [--pls-dist 2000] [--els-dist 50000]
"""
import os
import resource
import sys

import polars as pl

from gossamer import features as F

D = sys.argv[1].rstrip("/")
OUT = sys.argv[2].rstrip("/")


def arg(name, default, cast=float):
    return cast(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


Q = arg("--q", 0.05)
FLOOR = arg("--floor", 24, int)
PLS_DIST = arg("--pls-dist", 2000, int)
ELS_DIST = arg("--els-dist", 50000, int)
BIN = 1000
KEY = ["contig", "start"]
ANA = f"{D}/analysis"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
OMIM = "/scratch/twlab/Juan/GOSSAMER_Data/refs/omim_genemap2_parsed.tsv"
CLIN = f"{ANA}/clinvar/clinvar.20260905.dst.parquet"
os.makedirs(OUT, exist_ok=True)
funnel = []

# ---------------------------------------------------------------- 1. every cCRE
frames = []
for cls in ("PLS", "pELS", "dELS"):
    b = F.read_bed(f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz")
    frames.append(b.select(pl.col("feature_id").alias("ccre_id"), pl.col("chrom").alias("contig"),
                           pl.col("start").alias("ccre_start"), pl.col("end").alias("ccre_end"),
                           pl.lit(cls).alias("ccre_class")))
cc = pl.concat(frames)
funnel.append(dict(step="cCREs in SCREEN", n=cc.height))
print(f"cCREs: {cc.height:,} ({dict(cc.group_by('ccre_class').len().iter_rows())})", flush=True)

# ---------------------------------------------------------------- 2. which sit on differentiated bins
dst = (pl.read_parquet(f"{ANA}/cohort.dst_is_distorted.parquet", columns=KEY + ["dst_presence"])
         .rename({"dst_presence": "dst"}))
q = (pl.read_parquet(f"{ANA}/null/presence/cohort.dst_null.is_distorted.parquet", columns=KEY + ["q_bh"]))
rec = (pl.read_parquet(f"{D}/cohort_recurrence.parquet", columns=KEY + ["n_assemblies", "n_simple"])
         .with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple"))
         .select(KEY + ["n_nonsimple"]))
bins = (dst.join(q, on=KEY, how="full", coalesce=True).join(rec, on=KEY, how="full", coalesce=True)
           .with_columns(((pl.col("q_bh") < Q) & (pl.col("n_nonsimple") >= FLOOR)).fill_null(False).alias("diff_bin")))
print(f"bins: {bins.height:,}; ancestry-differentiated {int(bins['diff_bin'].sum()):,}", flush=True)

cb = (F.bin_overlaps(cc.select(pl.col("contig").alias("chrom"), pl.col("ccre_start").alias("start"),
                               pl.col("ccre_end").alias("end"), pl.col("ccre_id").alias("feature_id"),
                               pl.lit(".").alias("strand")), BIN)
        .select(pl.col("feature_id").alias("ccre_id"), pl.col("chrom").alias("contig"),
                pl.col("bin_start").alias("start")))
cb = cb.join(bins, on=KEY, how="left").with_columns(pl.col("diff_bin").fill_null(False))
per = (cb.group_by("ccre_id").agg(pl.len().alias("n_bins"), pl.col("diff_bin").sum().alias("n_diff_bins"),
                                  pl.col("dst").max().alias("dst_max"), pl.col("q_bh").min().alias("q_min"),
                                  pl.col("n_nonsimple").max().alias("n_nonsimple_max")))
cc = cc.join(per, on="ccre_id", how="left").with_columns(pl.col("n_diff_bins").fill_null(0))
hit = cc.filter(pl.col("n_diff_bins") > 0)
funnel.append(dict(step=f"cCREs with >=1 ancestry-differentiated bin (q<{Q}, n_nonsimple>={FLOOR})", n=hit.height))
print(f"differentiated cCREs: {hit.height:,} of {cc.height:,} "
      f"({dict(hit.group_by('ccre_class').len().iter_rows())})", flush=True)
hit.sort(["contig", "ccre_start"]).write_csv(f"{OUT}/ccre_gene_omim.ccres.tsv", separator="\t")

# ---------------------------------------------------------------- 3. link to genes by TSS distance
g = F.read_gtf(GTF, feature="gene", group_by="gene_name", keep_attrs=("gene_id", "gene_type"))
tss = g.with_columns(pl.when(pl.col("strand") == "+").then(pl.col("start")).otherwise(pl.col("end") - 1).alias("tss")) \
       .select(pl.col("chrom").alias("contig"), "tss", pl.col("feature_id").alias("gene_name"), "gene_id", "gene_type")
tss = tss.with_columns((pl.col("tss") // BIN * BIN).alias("start"))

win = hit.with_columns((pl.col("ccre_start") - ELS_DIST).clip(lower_bound=0).alias("ws"),
                       (pl.col("ccre_end") + ELS_DIST).alias("we"))
wb = (F.bin_overlaps(win.select(pl.col("contig").alias("chrom"), pl.col("ws").alias("start"),
                                pl.col("we").alias("end"), pl.col("ccre_id").alias("feature_id"),
                                pl.lit(".").alias("strand")), BIN)
        .select(pl.col("feature_id").alias("ccre_id"), pl.col("chrom").alias("contig"),
                pl.col("bin_start").alias("start")))
cand = (wb.join(tss, on=KEY, how="inner")
          .join(hit.select("ccre_id", "ccre_class", "ccre_start", "ccre_end", "n_diff_bins", "dst_max",
                           "q_min", "n_nonsimple_max"), on="ccre_id", how="inner")
          .with_columns(pl.when((pl.col("tss") >= pl.col("ccre_start")) & (pl.col("tss") < pl.col("ccre_end"))).then(0)
                          .when(pl.col("tss") < pl.col("ccre_start")).then(pl.col("ccre_start") - pl.col("tss"))
                          .otherwise(pl.col("tss") - (pl.col("ccre_end") - 1)).alias("distance_bp")))
cand = (cand.group_by("ccre_id", "ccre_class", "gene_id", "gene_name", "gene_type", "n_diff_bins", "dst_max",
                      "q_min", "n_nonsimple_max")
            .agg(pl.col("distance_bp").min())
            .with_columns(pl.when(pl.col("ccre_class") == "PLS").then(PLS_DIST).otherwise(ELS_DIST)
                            .alias("threshold_bp")))
links = (cand.filter(pl.col("distance_bp") <= pl.col("threshold_bp"))
             .with_columns((pl.col("distance_bp") == pl.col("distance_bp").min().over("ccre_id")).alias("is_nearest_gene")))
funnel.append(dict(step=f"cCRE->gene links (PLS <= {PLS_DIST}, ELS <= {ELS_DIST} bp to TSS)", n=links.height))
print(f"links: {links.height:,} over {links['ccre_id'].n_unique():,} cCREs and {links['gene_id'].n_unique():,} genes",
      flush=True)

# ---------------------------------------------------------------- 4. OMIM, and ClinVar as a GENE-LEVEL annotation
om = pl.read_csv(OMIM, separator="\t", infer_schema_length=10000)
om = (om.filter(pl.col("approved_symbol").is_not_null() & (pl.col("approved_symbol") != ""))
        .group_by(pl.col("approved_symbol").alias("gene_name"))
        .agg((pl.col("morbid_strict").cast(pl.Utf8).str.to_lowercase() == "true").any().alias("omim_morbid"),
             pl.col("mim_number").cast(pl.Utf8).unique().sort().str.join(",").alias("omim_mim"),
             pl.col("inheritance").drop_nulls().unique().sort().str.join(";").alias("omim_inheritance"),
             pl.col("phenotypes").drop_nulls().unique().sort().str.join(";;").alias("omim_phenotypes")))
links = links.join(om, on="gene_name", how="left").with_columns(pl.col("omim_morbid").fill_null(False))
links.sort(["ccre_id", "distance_bp"]).write_csv(f"{OUT}/ccre_gene_omim.links.tsv", separator="\t")
funnel.append(dict(step="links whose gene is OMIM morbid", n=int(links["omim_morbid"].sum())))

# the gene's GENOME-WIDE ClinVar burden -- context on the gene, never a filter
cv = (pl.read_parquet(CLIN, columns=["gene_symbol", "sig_class"])
        .filter(pl.col("gene_symbol").is_not_null())
        .group_by(pl.col("gene_symbol").alias("gene_name"))
        .agg(pl.len().alias("clinvar_n_all"),
             pl.col("sig_class").is_in(["P", "LP", "P/LP"]).sum().alias("clinvar_n_plp_genomewide")))

# and whether the gene's OWN body is differentiated -- the other path, for contrast
gb = (F.bin_overlaps(g.select("chrom", "start", "end", "feature_id", "strand"), BIN)
        .select(pl.col("feature_id").alias("gene_name"), pl.col("chrom").alias("contig"),
                pl.col("bin_start").alias("start"))
        .join(bins.select(KEY + ["diff_bin"]), on=KEY, how="left")
        .group_by("gene_name").agg(pl.col("diff_bin").fill_null(False).sum().alias("gene_body_diff_bins")))

genes = (links.filter(pl.col("omim_morbid"))
              .group_by("gene_name", "gene_id", "gene_type", "omim_mim", "omim_inheritance", "omim_phenotypes")
              .agg(pl.col("ccre_id").n_unique().alias("n_diff_ccres"),
                   pl.col("ccre_class").unique().sort().str.join(",").alias("ccre_classes"),
                   pl.col("distance_bp").min().alias("nearest_diff_ccre_bp"),
                   pl.col("is_nearest_gene").any().alias("is_nearest_gene_for_some_ccre"),
                   pl.col("dst_max").max().alias("dst_max"), pl.col("q_min").min().alias("q_min"),
                   pl.col("n_nonsimple_max").max().alias("n_nonsimple_max"))
              .join(cv, on="gene_name", how="left").join(gb, on="gene_name", how="left")
              .with_columns(pl.col("clinvar_n_plp_genomewide").fill_null(0),
                            pl.col("gene_body_diff_bins").fill_null(0))
              .sort(["n_diff_ccres", "dst_max"], descending=[True, True]))
genes.write_csv(f"{OUT}/ccre_gene_omim.genes.tsv", separator="\t")
funnel.append(dict(step="OMIM morbid genes linked to >=1 differentiated cCRE", n=genes.height))
funnel.append(dict(step="  of those, gene body itself has NO differentiated bin", n=int((genes["gene_body_diff_bins"] == 0).sum())))
pl.DataFrame(funnel).write_csv(f"{OUT}/ccre_gene_omim.funnel.tsv", separator="\t")

with pl.Config(tbl_rows=40, tbl_width_chars=200, float_precision=4, fmt_str_lengths=38):
    print("\n=== funnel ===")
    print(pl.DataFrame(funnel))
    print("\n=== OMIM genes with the most differentiated cCREs pointing at them ===")
    print(genes.head(20).select("gene_name", "n_diff_ccres", "ccre_classes", "nearest_diff_ccre_bp", "dst_max",
                                "gene_body_diff_bins", "clinvar_n_plp_genomewide"))
    print("\n=== the regulatory-only cases: gene body NOT differentiated ===")
    print(genes.filter(pl.col("gene_body_diff_bins") == 0).head(20)
               .select("gene_name", "n_diff_ccres", "ccre_classes", "nearest_diff_ccre_bp", "dst_max",
                       "clinvar_n_plp_genomewide", "omim_phenotypes"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GiB")
print(f"-> {OUT}/ccre_gene_omim.{{ccres,links,genes,funnel}}.tsv")
