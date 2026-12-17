"""WHICH genes and cCREs are population-differentiated: D_ST above a threshold.

Ranked on `__bpmean` (D_ST has no numerator/denominator so `__pooled` is null by
construction). Thresholds reported at 0.10 / 0.20 / 0.30 so the choice is visible rather
than baked in; the write-up's scale reads 0.3 as "~30% of the variation is attributable to
ancestry group".

Writes the hit lists as TSVs. Requires n_bins >= 3 for the metric so a single bin cannot
carry an element.
"""
import polars as pl

A = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice/analysis"
METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination",
           "ref_align_coverage_imbalance", "is_distorted", "is_strong"]
THR = [0.10, 0.20, 0.30]

# Minimum bins REQUIRED PER FEATURE CLASS, and they differ because the features do.
# A gene spans many 1 kb bins, so requiring 3 stops one bin carrying it. A SCREEN cCRE is
# 150-350 bp -- it spans ONE bin, occasionally two. Applying the gene threshold to cCREs
# excludes every one of them by construction and reports 0 hits, which is a filter artifact
# and looks exactly like a real negative. (It did, on the first run.)
MINBINS = {"GENES": 3, "cCREs": 1}

for tbl, label, idcols in (("cohort.dst.genes.parquet", "GENES",
                            ["feature_id", "chrom", "start", "end", "gene_type"]),
                           ("cohort.dst.ccre.parquet", "cCREs",
                            ["feature_id", "chrom", "start", "end", "ccre_class"])):
    d = pl.read_parquet(f"{A}/{tbl}")
    print(f"\n{'='*70}\n{label}   total {d.height:,}\n{'='*70}")
    print(f"{'metric':<30} {'scored':>9} {'>=0.10':>8} {'>=0.20':>8} {'>=0.30':>8}")
    print("-" * 66)
    for m in METRICS:
        col, nb = f"dst_value.{m}__bpmean", f"dst_value.{m}__n_bins"
        if col not in d.columns:
            continue
        s = d.filter(pl.col(col).is_not_null() & (pl.col(nb) >= MINBINS[label]))
        row = f"{m:<30} {s.height:>9,}"
        for t in THR:
            row += f" {s.filter(pl.col(col) >= t).height:>8,}"
        print(row)

    # hit lists at 0.20, per metric
    for m in METRICS:
        col, nb = f"dst_value.{m}__bpmean", f"dst_value.{m}__n_bins"
        if col not in d.columns:
            continue
        hits = (d.filter(pl.col(col).is_not_null() & (pl.col(nb) >= MINBINS[label])
                         & (pl.col(col) >= 0.20))
                 .select(idcols + [pl.col(nb).alias("n_bins"),
                                   pl.col(col).round(4).alias("dst")])
                 .sort("dst", descending=True))
        out = f"{A}/cohort.dst_hits.{label.lower().rstrip('s')}.{m}.tsv"
        hits.write_csv(out, separator="\t")
        print(f"\n  {m}  ->  {hits.height:,} hits at D_ST >= 0.20  -> {out.split('/')[-1]}")
        for r in hits.head(12).iter_rows(named=True):
            extra = r.get("gene_type") or r.get("ccre_class") or ""
            print(f"    {r['feature_id']:<22} {r['chrom']:<6} {r['start']:>11,} "
                  f"{str(extra)[:22]:<22} bins {r['n_bins']:>3}  {r['dst']:.4f}")
