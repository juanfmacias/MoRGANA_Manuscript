"""OMIM intersection for the genes under significant D_ST runs.

Juan, 2026-09-10: "go ahead and build the OMIM intersection". Nothing OMIM existed in GOSSAMER before
this; the download at /ref/twlab/data/Common_References/GRCh38_Annotations/genemap2.txt (2026-08-08,
GRCh38 coordinates) is joined here on ENSEMBL GENE ID (symbols are neither stable nor unique).

Definitions, kept explicit because "OMIM gene" is used loosely elsewhere:
  any_phenotype   the OMIM entry lists at least one phenotype
  morbid_strict   at least one phenotype with mapping key (3) -- molecular basis known -- that is
                  not a susceptibility {...} or non-disease [...] entry and not provisional (?)
  inheritance     the set of inheritance tokens OMIM gives (AD, AR, XL, XLD, XLR, ...)

For each quantity (value | presence) and metric, per gene under a q<0.05 run: the run statistics
carried from genes.<metric>.genes.tsv plus the OMIM columns. Summary per quantity x metric: number
of genes, number and fraction morbid (strict / any), the same fraction in the GENCODE v37 universe,
and a LENGTH-ADJUSTED expectation (universe genes binned by length decile; expected morbid count =
sum over hit genes of their decile's morbid rate) because long genes overlap runs by length alone.
Bin-level evidence throughout: a gene "under a run" overlaps at least one significant 1 kb bin.

EMITS  <refs>/omim_genemap2_parsed.tsv                  the parsed OMIM gene table (reusable, assembly-independent)
       <null_dir>[/presence]/explore/omim.<metric>.genes.tsv   per gene under runs, with OMIM columns
       <null_dir>/explore/omim_summary.tsv               per quantity x metric

Usage: omim_intersect.py <genemap2.txt> <gencode.gtf> <null_dir> <refs_dir>
"""
import glob
import os
import re
import sys

import polars as pl

sys.path.insert(0, "/scratch/twlab/Juan/GOSSAMER/src")
from gossamer import features as F  # noqa: E402

GENEMAP, GTF, NULLDIR, REFS = sys.argv[1], sys.argv[2], sys.argv[3].rstrip("/"), sys.argv[4].rstrip("/")

# ---------------------------------------------------------------- OMIM
PH = re.compile(r"^(?P<flag>[{\[?]*)(?P<name>.*?)[}\]]*,\s*(?P<mim>\d{6})\s*\((?P<key>[1-4])\)(?:,\s*(?P<inh>[^;]*))?$")
rows = []
for line in open(GENEMAP, encoding="utf-8", errors="replace"):
    if line.startswith("#") or not line.strip():
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 13:
        continue
    chrom, mim, symbols, gname, approved, entrez, ensg, phen = f[0], f[5], f[6], f[7], f[8], f[9], f[10], f[12]
    phens = [p.strip() for p in phen.split(";") if p.strip()] if phen else []
    parsed, strict, inh = [], False, set()
    for p in phens:
        m = PH.match(p)
        if not m:
            parsed.append(p); continue
        flag = m.group("flag") or ""
        key = m.group("key")
        susceptibility = "{" in flag; nondisease = "[" in flag; provisional = "?" in flag
        if key == "3" and not (susceptibility or nondisease or provisional):
            strict = True
        if m.group("inh"):
            inh |= {t.strip() for t in m.group("inh").split(",") if t.strip()}
        parsed.append(f"{m.group('name')} [{m.group('mim')}; key {key}{'; susc' if susceptibility else ''}{'; nondisease' if nondisease else ''}{'; provisional' if provisional else ''}]")
    rows.append(dict(omim_chrom=chrom, mim_number=mim, omim_symbols=symbols, omim_gene_name=gname,
                     approved_symbol=approved, entrez_id=entrez, ensembl_id=ensg,
                     n_phenotypes=len(phens), any_phenotype=len(phens) > 0, morbid_strict=strict,
                     inheritance="|".join(sorted(inh)), phenotypes=" ;; ".join(parsed)))
omim = pl.DataFrame(rows)
os.makedirs(REFS, exist_ok=True)
omim.write_csv(f"{REFS}/omim_genemap2_parsed.tsv", separator="\t")
print(f"OMIM genemap2: {omim.height:,} entries; with Ensembl id {omim.filter(pl.col('ensembl_id') != '').height:,}; "
      f"any phenotype {omim['any_phenotype'].sum():,}; morbid_strict {omim['morbid_strict'].sum():,} "
      f"(with Ensembl id: {omim.filter(pl.col('morbid_strict') & (pl.col('ensembl_id') != '')).height:,})", flush=True)
omim_e = (omim.filter(pl.col("ensembl_id") != "")
              .group_by("ensembl_id").agg(pl.col("mim_number").str.join("|"), pl.col("approved_symbol").first(),
                                          pl.col("n_phenotypes").sum(), pl.col("any_phenotype").any(),
                                          pl.col("morbid_strict").any(), pl.col("inheritance").str.join("|"),
                                          pl.col("phenotypes").str.join(" ;; ")))

# ---------------------------------------------------------------- universe (GENCODE v37 basic gene bodies)
genes = F.read_gtf(GTF, feature="gene", group_by="gene_name")
genes = (genes.rename({"feature_id": "gene_name"})
              .with_columns((pl.col("end") - pl.col("start")).alias("gene_bp"),
                            pl.col("gene_id").str.split(",").list.eval(pl.element().str.replace(r"\.\d+$", "")).alias("_ids")))
uni = (genes.explode("_ids").join(omim_e, left_on="_ids", right_on="ensembl_id", how="left")
            .group_by("gene_name").agg(pl.col("gene_bp").first(), pl.col("gene_type").first() if "gene_type" in genes.columns else pl.lit(None).alias("gene_type"),
                                       pl.col("morbid_strict").any().fill_null(False), pl.col("any_phenotype").any().fill_null(False)))
uni = uni.with_columns(((pl.col("gene_bp").rank("ordinal") - 1) * 10 // uni.height).cast(pl.Int32).alias("len_decile"))
dec = uni.group_by("len_decile").agg(pl.col("morbid_strict").mean().alias("rate_strict"), pl.col("any_phenotype").mean().alias("rate_any"),
                                     pl.len().alias("n"), pl.col("gene_bp").median().alias("median_bp")).sort("len_decile")
u_strict, u_any = uni["morbid_strict"].mean(), uni["any_phenotype"].mean()
print(f"universe: {uni.height:,} GENCODE v37 genes; morbid_strict {uni['morbid_strict'].sum():,} ({u_strict:.3%}); any phenotype {uni['any_phenotype'].sum():,} ({u_any:.3%})")
with pl.Config(float_precision=3):
    print("morbid rate by gene-length decile:"); print(dec)

# ---------------------------------------------------------------- per quantity x metric
summary = []
for qty, d in (("value", NULLDIR), ("presence", f"{NULLDIR}/presence")):
    for path in sorted(glob.glob(f"{d}/explore/genes.*.genes.tsv")):
        metric = os.path.basename(path)[len("genes."):-len(".genes.tsv")]
        g = pl.read_csv(path, separator="\t")
        g = g.with_columns(pl.col("gene_id").cast(pl.Utf8).str.split(",").list.eval(pl.element().str.replace(r"\.\d+$", "")).alias("_ids"))
        j = (g.explode("_ids").join(omim_e, left_on="_ids", right_on="ensembl_id", how="left")
               .group_by("gene_name", maintain_order=True)
               .agg(pl.exclude(["gene_name", "_ids", "mim_number", "approved_symbol", "n_phenotypes", "any_phenotype", "morbid_strict", "inheritance", "phenotypes"]).first(),
                    pl.col("mim_number").drop_nulls().str.join("|").alias("mim_number"),
                    pl.col("approved_symbol").drop_nulls().first().alias("omim_symbol"),
                    pl.col("n_phenotypes").sum().fill_null(0).alias("n_phenotypes"),
                    pl.col("any_phenotype").any().fill_null(False).alias("any_phenotype"),
                    pl.col("morbid_strict").any().fill_null(False).alias("morbid_strict"),
                    pl.col("inheritance").drop_nulls().str.join("|").alias("inheritance"),
                    pl.col("phenotypes").drop_nulls().str.join(" ;; ").alias("phenotypes"))
               .join(uni.select("gene_name", "len_decile"), on="gene_name", how="left"))
        out = f"{d}/explore/omim.{metric}.genes.tsv"
        j.sort(["morbid_strict", "max_dst"], descending=[True, True]).write_csv(out, separator="\t")
        n = j.height; ns = int(j["morbid_strict"].sum()); na = int(j["any_phenotype"].sum())
        exp_strict = float(j.join(dec, on="len_decile", how="left")["rate_strict"].fill_null(u_strict).sum())
        exp_any = float(j.join(dec, on="len_decile", how="left")["rate_any"].fill_null(u_any).sum())
        summary.append(dict(quantity=qty, metric=metric, n_genes=n, n_morbid_strict=ns, frac_morbid_strict=ns / n if n else None,
                            universe_frac_strict=u_strict, expected_strict_length_adj=exp_strict, ratio_strict_length_adj=(ns / exp_strict) if exp_strict else None,
                            n_any_phenotype=na, frac_any=na / n if n else None, universe_frac_any=u_any,
                            expected_any_length_adj=exp_any, ratio_any_length_adj=(na / exp_any) if exp_any else None,
                            median_gene_bp_hits=float(j["gene_bp"].median()) if "gene_bp" in j.columns else None))
        print(f"  {qty:8s} {metric:30s} genes {n:6,}  morbid_strict {ns:5,} ({ns / n:.1%}; length-adjusted expected {exp_strict:,.0f}, ratio {ns / exp_strict:.2f})  -> {out}", flush=True)
s = pl.DataFrame(summary)
s.write_csv(f"{NULLDIR}/explore/omim_summary.tsv", separator="\t")
with pl.Config(tbl_rows=20, tbl_width_chars=220, float_precision=3):
    print("\nsummary:"); print(s.select("quantity", "metric", "n_genes", "n_morbid_strict", "frac_morbid_strict", "universe_frac_strict",
                                       "expected_strict_length_adj", "ratio_strict_length_adj", "n_any_phenotype", "ratio_any_length_adj", "median_gene_bp_hits"))
    # the strongest morbid genes under presence runs, leakage first
    for metric in ("ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance"):
        p = f"{NULLDIR}/presence/explore/omim.{metric}.genes.tsv"
        if os.path.exists(p):
            t = pl.read_csv(p, separator="\t").filter(pl.col("morbid_strict") & (pl.col("n_hap_at_max") >= 200)).sort("max_dst", descending=True)
            print(f"\nmorbid_strict genes under PRESENCE runs, {metric}, n_hap >= 200, top 25 by D_ST:")
            print(t.select("gene_name", "chrom", "gene_start", "n_sig_bins", "best_q", "max_dst", "n_hap_at_max", "outlier_cluster", "outlier_dir", "inheritance",
                           pl.col("phenotypes").str.slice(0, 70)).head(25))
