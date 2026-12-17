"""Per reference interval and pCLAI cluster: the FRACTION of haplotypes carrying that local ancestry
whose motif call is distorted / strong -- the per-cluster form of the number Juan tracks
(% bins distorted), as browser-track-ready tables.

Juan, 2026-09-09: "could we get a %strong and %distorted set of browser tracks? one for each for
each PCLAI cluster?"

Unit is the HAPLOTYPE, grouping is the haplotype's LOCAL ancestry at that interval (pCLAI
window centroid), exactly as in pclai_dst.py -- same prep files, same filters (autosomes only:
pCLAI calls nothing on chrX/chrY; definitional bins and uncalled windows dropped), same
`--min-group` floor so a cluster represented by one or two haplotypes at an interval is not
painted as 0% or 100%. Rolled up PER CONTIG (every group key contains contig) so the peak is a
chromosome, not the genome -- the eager whole-cohort collect corrupted tables on 2026-09-08.

Cluster LABELS: pCLAI names clusters by their PC-space centroid, e.g. "(-1.743,0.207)"; there is
no ancestry name on record for them and none is invented here. Track names use a filename-safe
form of the centroid, `c-1.743_0.207`, and the mapping is written beside the table.

EMITS  <out>.parquet   contig start end cluster label n_hap n_distorted n_strong pct_distorted pct_strong
       <out>.params.json   the parameters and the cluster -> label mapping

Usage: pclai_pct_by_cluster.py <pclai_dir> <out_prefix> [--min-group 3] [--chrom chrN ...]
"""
import glob
import json
import re
import sys

import polars as pl

PREP = sys.argv[1].rstrip("/")
OUT = sys.argv[2]
MIN_GROUP = int(sys.argv[sys.argv.index("--min-group") + 1]) if "--min-group" in sys.argv else 3
CHROMS = [sys.argv[i + 1] for i, a in enumerate(sys.argv) if a == "--chrom"] or None
SEX_CHROM = ["chrX", "chrY"]
KEY = ["contig", "start", "end"]

files = sorted(glob.glob(f"{PREP}/*.pclai_metrics.parquet"))
if not files:
    raise SystemExit(f"no *.pclai_metrics.parquet in {PREP}")
print(f"{len(files)} haplotypes; min-group = {MIN_GROUP}", flush=True)

lf = (pl.concat([pl.scan_parquet(f) for f in files], how="vertical_relaxed")
        .filter(~pl.col("contig").is_in(SEX_CHROM) | pl.col("contig").is_null())
        .filter(pl.col("cluster").is_not_null() & ~pl.col("is_definitional")
                & pl.col("is_distorted").is_not_null() & pl.col("is_strong").is_not_null()))
if CHROMS:
    lf = lf.filter(pl.col("contig").is_in(CHROMS))
sel = lf.select(*KEY, "cluster", pl.col("is_distorted").cast(pl.Int32).alias("d"),
                pl.col("is_strong").cast(pl.Int32).alias("s"))

seen = set()
for f in files:
    seen |= set(pl.scan_parquet(f).select("contig").unique().collect()["contig"].to_list())
contigs = sorted(c for c in seen if c is not None and c not in SEX_CHROM
                 and (not CHROMS or c in CHROMS))

parts, n_obs = [], 0
for c in contigs:
    d = sel.filter(pl.col("contig") == c).collect()
    n_obs += d.height
    r = (d.group_by(KEY + ["cluster"])
           .agg(pl.len().alias("n_hap"), pl.col("d").sum().alias("n_distorted"),
                pl.col("s").sum().alias("n_strong"))
           .filter(pl.col("n_hap") >= MIN_GROUP))
    parts.append(r)
    print(f"  {c:>6s}: {d.height:>13,} observations -> {r.height:>9,} (interval, cluster) rows",
          flush=True)
res = pl.concat(parts, how="vertical")
print(f"  {n_obs:,} (haplotype, bin) observations over {len(contigs)} contigs", flush=True)


def safe(label: str) -> str:
    # "(-1.743,0.207)" -> "c-1.743_0.207"
    return "c" + re.sub(r"[(),\s]+", "_", label).strip("_")


clusters = sorted(res["cluster"].unique().to_list())
labels = {k: safe(k) for k in clusters}
assert len(set(labels.values())) == len(labels), labels
res = (res.with_columns(pl.col("cluster").replace_strict(labels, return_dtype=pl.Utf8).alias("label"),
                        (pl.col("n_distorted") / pl.col("n_hap")).alias("pct_distorted"),
                        (pl.col("n_strong") / pl.col("n_hap")).alias("pct_strong"))
          .select(*KEY, "cluster", "label", "n_hap", "n_distorted", "n_strong",
                  "pct_distorted", "pct_strong")
          .sort([*KEY, "cluster"]))
res.write_parquet(f"{OUT}.parquet")
json.dump({"haplotypes": len(files), "min_group": MIN_GROUP, "contigs": contigs,
           "sex_chromosomes_dropped": SEX_CHROM, "clusters": labels,
           "definition": "per (interval, cluster): n_hap = haplotypes whose pCLAI window at the "
                         "interval is that cluster; pct_* = n_*/n_hap; rows with n_hap < min_group dropped"},
          open(f"{OUT}.params.json", "w"), indent=1)
print(f"-> {OUT}.parquet   {res.height:,} (interval, cluster) rows, "
      f"{res.select(KEY).n_unique():,} intervals, {len(clusters)} clusters")
print(f"-> {OUT}.params.json")
print("\ncluster -> label:")
for k, v in labels.items():
    print(f"  {k:>18s} -> {v}")

# sanity, not interpretation: per cluster, how many intervals and the pooled fractions
summ = (res.group_by("label")
           .agg(pl.len().alias("intervals"), pl.col("n_hap").sum().alias("hap_bins"),
                pl.col("n_distorted").sum().alias("distorted_hap_bins"),
                pl.col("n_strong").sum().alias("strong_hap_bins"),
                pl.col("n_hap").median().alias("median_n_hap"))
           .with_columns((pl.col("distorted_hap_bins") / pl.col("hap_bins")).alias("pooled_pct_distorted"),
                         (pl.col("strong_hap_bins") / pl.col("hap_bins")).alias("pooled_pct_strong"))
           .sort("label"))
with pl.Config(tbl_rows=20, tbl_width_chars=160, fmt_float="full"):
    print(summ)
