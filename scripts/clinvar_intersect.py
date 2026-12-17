"""ClinVar variants intersected with the cohort D_ST tables.

Juan, 2026-09-10: "fetch it and build the clinvar intersection". ClinVar GRCh38 VCF (release in the
header's fileDate) is parsed to one row per variant record, mapped to its 1 kb reference bin, and
joined to: the five D_ST tables (dst_value, dst_presence, invariance class), the value and presence
permutation nulls (q_bh), and the per-pCLAI-cluster %distorted / %strong at that bin. Nothing about the
variant's own detectability is inferred; this says which asserted variants sit in bins whose
distortion status is ancestry-structured across the 456 haplotypes.

Parsing notes: ClinVar uses NCBI chromosome names (1..22, X, Y, MT) -> chr-prefixed here (MT -> chrM);
CLNSIG may hold several values joined by '|' or '/', and the aggregate class is reduced to one of
P (Pathogenic incl. P/LP), LP, B, LB, VUS, Conflicting, Other/Not provided; CLNREVSTAT is kept and a
`stars` column (0..4) derived from it; GENEINFO gives symbol:id pairs, first symbol kept plus the full
string; CLNVC is the variant type. Positions are 1-based in the VCF; the bin is (pos-1)//1000*1000.

EMITS <out_dir>/clinvar.<release>.dst.parquet     one row per ClinVar record with all joined columns
      <out_dir>/clinvar.<release>.summary.tsv     per CLNSIG class x metric x quantity: n variants, n in scored bins,
                                                   n in q<0.05 bins, fraction, ratio vs all ClinVar records
      <out_dir>/clinvar.<release>.pathogenic_in_sig_bins.tsv   P/LP variants in a presence-significant bin (leakage,
                                                   contamination or coverage), with genes, D_ST, q, per-cluster %distorted
Usage: clinvar_intersect.py <clinvar.vcf.gz> <analysis_dir> <out_dir> [--q 0.05]
"""
import gzip
import os
import re
import sys

import polars as pl

VCF, ANA, OUT = sys.argv[1], sys.argv[2].rstrip("/"), sys.argv[3].rstrip("/")
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
os.makedirs(OUT, exist_ok=True)
METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance", "is_distorted", "is_strong"]
KEY = ["contig", "start"]

# ---------------------------------------------------------------- parse
release, rows = None, []
# AF_ESP / AF_EXAC / AF_TGP added 2026-09-13 for Figure 7's supplementary allele-frequency view: ClinVar carries no
# AF of its own but redistributes these three, and they are the only population frequencies attached to the records
# themselves. They are SPARSE (most records have none) and come from three different panels — do not average them;
# pick one per figure and name it.
want = ("ALLELEID", "CLNSIG", "CLNREVSTAT", "CLNDN", "GENEINFO", "CLNVC", "RS", "MC", "ORIGIN", "ONC", "SCI",
        "AF_ESP", "AF_EXAC", "AF_TGP")
with gzip.open(VCF, "rt", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        if line.startswith("##"):
            if line.startswith("##fileDate="):
                release = line.strip().split("=", 1)[1]
            continue
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t", 8)
        chrom = f[0]
        if chrom == "MT": chrom = "chrM"
        elif not chrom.startswith("chr"): chrom = "chr" + chrom
        info = {}
        for kv in f[7].split(";"):
            k, _, v = kv.partition("=")
            if k in want:
                info[k] = v
        rows.append((chrom, int(f[1]), f[2], f[3], f[4], info.get("ALLELEID"), info.get("CLNSIG", ""), info.get("CLNREVSTAT", ""),
                     info.get("CLNDN", ""), info.get("GENEINFO", ""), info.get("CLNVC", ""), info.get("RS", ""), info.get("MC", ""),
                     info.get("ORIGIN", ""), info.get("ONC", ""), info.get("SCI", ""),
                     info.get("AF_ESP", ""), info.get("AF_EXAC", ""), info.get("AF_TGP", "")))
release = (release or "unknown").replace("-", "")
v = pl.DataFrame(rows, schema=["contig", "pos", "variation_id", "ref", "alt", "allele_id", "clnsig", "clnrevstat", "clndn",
                                "geneinfo", "clnvc", "rs", "mc", "origin", "onc", "sci",
                                "af_esp", "af_exac", "af_tgp"], orient="row")
v = v.with_columns([pl.col(c).replace("", None).cast(pl.Float64) for c in ("af_esp", "af_exac", "af_tgp")])
print(f"ClinVar {release}: {v.height:,} records on {v['contig'].n_unique()} contigs", flush=True)
print("  allele frequencies present: " + ", ".join(f"{c} {v[c].is_not_null().sum():,}" for c in ("af_esp", "af_exac", "af_tgp")), flush=True)


def sig_class(s: str) -> str:
    t = s.replace("/", "|").lower()
    if "conflicting" in t: return "Conflicting"
    if "likely_pathogenic" in t and "pathogenic" in t.replace("likely_pathogenic", ""): return "P/LP"
    if t.startswith("pathogenic") or "|pathogenic" in t: return "P"
    if "likely_pathogenic" in t: return "LP"
    if "likely_benign" in t and "benign" in t.replace("likely_benign", ""): return "B/LB"
    if t.startswith("benign") or "|benign" in t: return "B"
    if "likely_benign" in t: return "LB"
    if "uncertain" in t: return "VUS"
    if not t or "not_provided" in t or "no_classification" in t: return "Not provided"
    return "Other"


STARS = {"practice_guideline": 4, "reviewed_by_expert_panel": 3, "criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "criteria_provided,_conflicting_classifications": 1, "criteria_provided,_single_submitter": 1}
v = v.with_columns(pl.col("clnsig").map_elements(sig_class, return_dtype=pl.Utf8).alias("sig_class"),
                   pl.col("clnrevstat").map_elements(lambda s: STARS.get(s, 0), return_dtype=pl.Int32).alias("stars"),
                   pl.col("geneinfo").str.extract(r"^([^:|]+)").alias("gene_symbol"),
                   ((pl.col("pos") - 1) // 1000 * 1000).alias("start"))
print(v.group_by("sig_class").len().sort("len", descending=True))

# ---------------------------------------------------------------- joins
pct = pl.read_parquet(f"{ANA}/cohort.pct_by_cluster.parquet")
pctw = (pct.pivot(values="pct_distorted", index=["contig", "start"], on="label", aggregate_function="first")
           .rename({c: f"pct_distorted.{c}" for c in pct["label"].unique().to_list()}))
t = v.join(pctw, on=KEY, how="left")
for m in METRICS:
    d = pl.read_parquet(f"{ANA}/cohort.dst_{m}.parquet", columns=KEY + ["n_hap", "dst_value", "dst_presence", "invariance"])
    d = d.rename({"n_hap": f"n_hap.{m}", "dst_value": f"dst_value.{m}", "dst_presence": f"dst_presence.{m}", "invariance": f"invariance.{m}"})
    t = t.join(d, on=KEY, how="left")
    for qty, nd in (("value", f"{ANA}/null"), ("presence", f"{ANA}/null/presence")):
        p = f"{nd}/cohort.dst_null.{m}.parquet"
        if os.path.exists(p):
            n = pl.read_parquet(p, columns=KEY + ["q_bh"]).rename({"q_bh": f"q_{qty}.{m}"})
            t = t.join(n, on=KEY, how="left")
out = f"{OUT}/clinvar.{release}.dst.parquet"
t.write_parquet(out)
print(f"-> {out}   {t.height:,} rows x {t.width} cols", flush=True)

# ---------------------------------------------------------------- summaries
rows = []
tot = t.height
for m in METRICS:
    for qty in ("value", "presence"):
        qc = f"q_{qty}.{m}"
        if qc not in t.columns:
            continue
        base_scored = t.filter(pl.col(qc).is_not_null()).height
        base_sig = t.filter(pl.col(qc) < Q).height
        for (cls,), sub in t.group_by(["sig_class"]):
            ns = sub.filter(pl.col(qc).is_not_null()).height; nq = sub.filter(pl.col(qc) < Q).height
            rows.append(dict(metric=m, quantity=qty, sig_class=cls, n_variants=sub.height, n_in_scored_bins=ns, n_in_sig_bins=nq,
                             frac_in_sig_bins=nq / sub.height, all_clinvar_frac=base_sig / tot,
                             ratio_vs_all_clinvar=(nq / sub.height) / (base_sig / tot) if base_sig else None,
                             frac_of_scored_sig=(nq / ns) if ns else None))
s = pl.DataFrame(rows).sort(["metric", "quantity", "sig_class"])
s.write_csv(f"{OUT}/clinvar.{release}.summary.tsv", separator="\t")
with pl.Config(tbl_rows=80, tbl_width_chars=200, float_precision=4):
    print("\nfraction of ClinVar records whose bin is significant (presence quantity), by class:")
    print(s.filter(pl.col("quantity") == "presence").select("metric", "sig_class", "n_variants", "n_in_scored_bins", "n_in_sig_bins", "frac_in_sig_bins", "ratio_vs_all_clinvar"))

sigcols = [f"q_presence.{m}" for m in ("ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance") if f"q_presence.{m}" in t.columns]
pat = (t.filter(pl.col("sig_class").is_in(["P", "LP", "P/LP"]) & pl.any_horizontal([pl.col(c) < Q for c in sigcols]))
         .sort(["stars", "pos"], descending=[True, False]))
pcols = [c for c in t.columns if c.startswith("pct_distorted.")]
keep = ["contig", "pos", "ref", "alt", "variation_id", "gene_symbol", "sig_class", "stars", "clnrevstat", "clndn", "clnvc", "mc"] + \
       [f"dst_presence.{m}" for m in METRICS[:3]] + sigcols + [f"n_hap.{METRICS[0]}"] + pcols
pat.select([c for c in keep if c in pat.columns]).write_csv(f"{OUT}/clinvar.{release}.pathogenic_in_sig_bins.tsv", separator="\t")
print(f"\nP/LP records in a presence-significant bin (leakage/contamination/coverage): {pat.height:,} of "
      f"{t.filter(pl.col('sig_class').is_in(['P', 'LP', 'P/LP'])).height:,} P/LP records; by stars: {pat.group_by('stars').len().sort('stars').to_dicts()}")
with pl.Config(tbl_rows=40, tbl_width_chars=220, float_precision=3, fmt_str_lengths=40):
    print(pat.filter(pl.col("stars") >= 2).select("contig", "pos", "gene_symbol", "sig_class", "stars", "clndn", "clnvc",
                                                  *[f"dst_presence.{m}" for m in METRICS[:3]], *pcols).head(40))
