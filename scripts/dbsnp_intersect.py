"""dbSNP density intersected with the cohort D_ST tables.

Per 1 kb GRCh38 bin, dbSNP build 154 record counts (all / SNV / COMMON-flagged / common SNV, from
dbsnp_bin_counts.sbatch) are joined to every scored D_ST bin and its q, for both quantities and all
five metrics. Questions answered, bin-level:
  * does D_ST significance track variant density?  significance fraction and ratio by density decile
    (deciles over the metric's SCORED bins, so each decile holds the same number of bins);
  * how dense are significant vs non-significant bins?  quantiles of n_all / n_common per class;
  * the density columns are also written back as an annotation table so they sit beside gene_part,
    RepeatMasker, GIAB etc. for any later per-bin analysis.
Common SNVs are the informative layer: total dbSNP density is dominated by rare/singleton
submissions and by how often a region was sequenced; the COMMON flag (MAF >= 1% in >= 1 1000G
population) is closer to real population diversity -- and a bin with many common SNVs is also a bin
where a reference allele is likely to be the minority for some ancestry.

EMITS <refs>/dbsnp_b154_bins.1kb.parquet
      <out_dir>/dbsnp.<quantity>.<metric>.tsv     per density decile (n_all and n_common_snv separately)
      <out_dir>/dbsnp_summary.tsv                 stacked
Usage: dbsnp_intersect.py <bins.tsv> <analysis_dir> <out_dir> <refs_dir> [--q 0.05]
"""
import os
import sys

import polars as pl

TSV, ANA, OUT, REFS = sys.argv[1], sys.argv[2].rstrip("/"), sys.argv[3].rstrip("/"), sys.argv[4].rstrip("/")
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
os.makedirs(OUT, exist_ok=True)
METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance", "is_distorted", "is_strong"]
KEY = ["contig", "start"]

PQ = f"{REFS}/dbsnp_b154_bins.1kb.parquet"
if TSV.endswith(".parquet"):
    b = pl.read_parquet(TSV)
else:  # first pass after dbsnp_bin_counts.sbatch: the awk TSV becomes the one canonical (columnar) refs table
    b = pl.read_csv(TSV, separator="\t", schema_overrides={"contig": pl.Utf8, "start": pl.Int64})
    b.write_parquet(PQ)
    os.remove(TSV)
print(f"dbSNP b154 bins: {b.height:,}; records {b['n_all'].sum():,} (SNV {b['n_snv'].sum():,}, COMMON {b['n_common'].sum():,}, "
      f"common SNV {b['n_common_snv'].sum():,}); per-bin median n_all {b['n_all'].median():.0f}, n_common_snv {b['n_common_snv'].median():.0f}", flush=True)

rows = []
for qty, nd in (("value", f"{ANA}/null"), ("presence", f"{ANA}/null/presence")):
    for m in METRICS:
        dcol = "dst_presence" if qty == "presence" else "dst_value"
        dpath, npath = f"{ANA}/cohort.dst_{m}.parquet", f"{nd}/cohort.dst_null.{m}.parquet"
        if not (os.path.exists(dpath) and os.path.exists(npath)):
            continue
        d = pl.read_parquet(dpath, columns=KEY + [dcol]).filter(pl.col(dcol).is_not_null()).rename({dcol: "dst"})
        n = pl.read_parquet(npath, columns=KEY + ["q_bh"])
        t = (d.join(n, on=KEY, how="left").join(b, on=KEY, how="left")
               .with_columns([pl.col(c).fill_null(0) for c in ("n_all", "n_snv", "n_common", "n_common_snv")]))
        tq = t.filter(pl.col("q_bh").is_not_null())
        base = tq.filter(pl.col("q_bh") < Q).height / tq.height if tq.height else 0.0
        sig = tq.filter(pl.col("q_bh") < Q); non = tq.filter(pl.col("q_bh") >= Q)
        print(f"  {qty:8s} {m:30s} scored {t.height:>9,}  sig frac {base:.3%}  median n_all sig/non {sig['n_all'].median():.0f}/{non['n_all'].median():.0f}  "
              f"median common-SNV sig/non {sig['n_common_snv'].median():.0f}/{non['n_common_snv'].median():.0f}", flush=True)
        for dens in ("n_all", "n_common_snv"):
            tq2 = tq.with_columns(((pl.col(dens).rank("ordinal") - 1) * 10 // tq.height).cast(pl.Int32).alias("decile"))
            for (dec,), sub in tq2.group_by(["decile"]):
                ns = sub.filter(pl.col("q_bh") < Q).height
                rows.append(dict(quantity=qty, metric=m, density=dens, decile=int(dec), n_bins=sub.height,
                                 density_min=int(sub[dens].min()), density_median=float(sub[dens].median()), density_max=int(sub[dens].max()),
                                 n_sig=ns, frac_sig=ns / sub.height, ratio=(ns / sub.height) / base if base else None,
                                 mean_dst=float(sub["dst"].mean())))
res = pl.DataFrame(rows).sort(["quantity", "metric", "density", "decile"])
res.write_csv(f"{OUT}/dbsnp_summary.tsv", separator="\t")
for (qty, m), sub in res.group_by(["quantity", "metric"]):
    sub.sort(["density", "decile"]).write_csv(f"{OUT}/dbsnp.{qty}.{m}.tsv", separator="\t")
print(f"-> {OUT}/dbsnp_summary.tsv ({res.height} rows)")
with pl.Config(tbl_rows=80, tbl_width_chars=180, float_precision=3):
    for m in ("ref_align_source_leakage", "ref_align_sink_contamination", "ref_align_coverage_imbalance"):
        print(f"\n=== presence / {m}: significance by common-SNV density decile ===")
        print(res.filter((pl.col("quantity") == "presence") & (pl.col("metric") == m) & (pl.col("density") == "n_common_snv"))
                 .select("decile", "n_bins", "density_min", "density_median", "density_max", "n_sig", "frac_sig", "ratio", "mean_dst"))
