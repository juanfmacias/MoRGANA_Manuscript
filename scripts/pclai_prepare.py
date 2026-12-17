"""Stage A: join a haplotype's reference-track distortion metrics to its LOCAL ancestry cluster.

Feeds pclai_dst.py. One task per haplotype; writes a compact per-haplotype parquet so the
cross-haplotype pass never re-reads a full annotations.parquet.

THE CLUSTER LABEL IS COLUMN 10 of the pCLAI BED (Juan, 2026-08-15: "the last field is the
cluster assignment"). It is a centroid string like `(0.477,-0.507)`, and there are exactly FOUR
across all 463 files. Column 4 carries a per-window continuous coordinate as well; that is NOT
what is used here. A haplotype uses 2-3 clusters along its genome, which is the point -- ancestry
is LOCAL, so the group label is a property of (haplotype, interval), never of the donor.

UNIT OF ANALYSIS IS THE HAPLOTYPE. Donor is not modelled at all (Juan: "bypass donor altogether
... hap1 and hap2 within a donor are modeled independently by me"). So no nesting: at each
interval every haplotype is one observation, labelled by its own local cluster.

ANCESTRY WINDOWS ARE ~100 kb AND BINS ARE 1 kb, so ~100 adjacent bins inherit one label. That is
expected and fine for a per-interval statistic; it only means neighbouring bins are not
independent, which matters for downstream testing, not for the estimate.

SEX CHROMOSOMES ARE DROPPED, BY DECISION (Juan, 2026-09-05: "for PCLAI considerations let us
drop the sex chromosomes"). They were already absent from every D_ST table -- pCLAI returns ZERO
ancestry calls on chrX and chrY, so every bin there failed `cluster.is_not_null()` downstream
(traced 2026-09-05, job 46601565: 151,529 chrX and 2,115 chrY bins reach this stage per
haplotype, 0.0% with a call). Dropping them HERE changes no number; it makes the exclusion a
stated decision instead of a silent consequence of missing ancestry data, and it stops a future
pCLAI release that does call the sex chromosomes from quietly changing the denominator.
D_ST from this pipeline is an AUTOSOME-ONLY statistic and every percentage is a percentage of
autosomal intervals.

chrM is NOT dropped. It also gets no ancestry call and so contributes nothing, but excluding it
is not a decision Juan has made and the standing rule is to exclude only what was asked for.

DEFINITIONAL BINS ARE FLAGGED, NOT DROPPED HERE. A reference bin with no syntenic donor source
scores contamination 1.0 by construction, and only `ref_align_coverage_imbalance` reports the
flag (leakage and contamination both hardcode status "ok"). The flag is recovered by node_id and
carried through as `is_definitional`, so the aggregation stage can drop it -- deciding that here
would bake one choice into the intermediate.

Usage: pclai_prepare.py <packet_dir> <assembly> <pclai_bed> <out_dir>
"""
import os
import sys

import polars as pl

PKT, ASM, BED, OUT = sys.argv[1].rstrip("/"), sys.argv[2], sys.argv[3], sys.argv[4].rstrip("/")
os.makedirs(OUT, exist_ok=True)

SEX_CHROM = ["chrX", "chrY"]        # dropped by decision, see the docstring

METRICS = ["ref_align_source_leakage", "ref_align_sink_contamination",
           "ref_align_coverage_imbalance"]
FLAG_SOURCE = "ref_align_coverage_imbalance"   # the only one that reports no_synteny_source

# Motif-derived INDICATORS, added 2026-08-29 (Juan: run D_ST on coverage imbalance,
# contamination, distorted and strong). `distorted` and `strong` are the motif CLASSIFIER's
# own reference-track calls, not a threshold on a continuous metric -- distinct from
# pclai_dst's `dst_presence`, which thresholds a metric at --hi. Carried as 0/1 so the same
# variance partition applies to them unchanged.
#   is_distorted  motif != simple
#   is_strong     motif_family in {strong, structural_relocation}  (not simple, not moderate)
MOTIF_INDICATORS = ["is_distorted", "is_strong"]

ann = pl.read_parquet(f"{PKT}/{ASM}.annotations.parquet",
                      columns=["coordinate_system", "node_id", "contig", "start", "end",
                               "metric_name", "metric_value", "status"])
r = ann.filter(pl.col("coordinate_system") == "reference")
flagged = set(r.filter((pl.col("metric_name") == FLAG_SOURCE) & (pl.col("status") != "ok"))
               ["node_id"].to_list())

wide = None
for m in METRICS:
    s = (r.filter(pl.col("metric_name") == m)
          .select("node_id", "contig", "start", "end", pl.col("metric_value").alias(m)))
    wide = s if wide is None else wide.join(s.drop("contig", "start", "end"),
                                            on="node_id", how="full", coalesce=True)
wide = wide.with_columns(pl.col("node_id").is_in(list(flagged)).alias("is_definitional"))
print(f"[{ASM}] {wide.height:,} reference bins; definitional {len(flagged):,}", flush=True)

# ---- drop the sex chromosomes, and say how many bins that was ----
n_before = wide.height
sex = wide.filter(pl.col("contig").is_in(SEX_CHROM))
if sex.height:
    for c, n in sex.group_by("contig").len().sort("contig").iter_rows():
        print(f"[{ASM}] DROP {c}: {n:,} bins (pCLAI makes no ancestry call there)", flush=True)
wide = wide.filter(~pl.col("contig").is_in(SEX_CHROM) | pl.col("contig").is_null())
print(f"[{ASM}] {n_before:,} -> {wide.height:,} bins after dropping "
      f"{'/'.join(SEX_CHROM)}; autosome-only from here", flush=True)

# ---- local ancestry: BED4+ where column 10 (1-based) is the cluster centroid string ----
anc = pl.read_csv(BED, separator="\t", has_header=False, comment_prefix="#",
                  infer_schema_length=0,
                  new_columns=[f"c{i}" for i in range(1, 11)])
# PC COORDINATES (Juan, 2026-09-05: "yes add the PC coordinates"). Column 4 is the window
# name with the haplotype's OWN position in pCLAI's PC space embedded at the end:
#     HG00097/h1/chr1_w0001_(0.438,-1.398)
# That is distinct from column 10, the CENTROID the window was assigned to, e.g.
# (0.445,-1.314). D_ST groups on the centroid; the continuous position was not carried until
# now, which left the four discrete clusters as the only ancestry view available.
# w_start / w_end are carried too so bins can be regrouped into their ~100 kb windows.
PC_RE = r"\((-?[0-9.]+),(-?[0-9.]+)\)\s*$"
anc = (anc.select(pl.col("c1").alias("contig"),
                  pl.col("c2").cast(pl.Int64).alias("w_start"),
                  pl.col("c3").cast(pl.Int64).alias("w_end"),
                  pl.col("c5").cast(pl.Int64).alias("score"),
                  pl.col("c10").alias("cluster"),
                  pl.col("c4").str.extract(PC_RE, 1).cast(pl.Float64).alias("pc1"),
                  pl.col("c4").str.extract(PC_RE, 2).cast(pl.Float64).alias("pc2"))
          .sort(["contig", "w_start"]))
n_nopc = anc.filter(pl.col("pc1").is_null() | pl.col("pc2").is_null()).height
if n_nopc:
    raise SystemExit(f"[{ASM}] {n_nopc:,} of {anc.height:,} windows have no parseable PC "
                     f"coordinate in column 4 -- the BED is not the format this expects. "
                     f"Refusing to write a parquet with silently-null pc1/pc2.")
print(f"[{ASM}] {anc.height:,} ancestry windows, clusters: "
      f"{sorted(anc['cluster'].unique().to_list())}", flush=True)
print(f"[{ASM}] PC coordinates parsed for all windows: "
      f"pc1 {anc['pc1'].min():.3f}..{anc['pc1'].max():.3f}  "
      f"pc2 {anc['pc2'].min():.3f}..{anc['pc2'].max():.3f}", flush=True)

# assign each bin the window containing its start: backward asof, then verify containment.
# asof alone would attach a bin to the previous window across a gap, so the end check is required.
wide = wide.sort(["contig", "start"])
inside = pl.col("start") < pl.col("w_end")
j = (wide.join_asof(anc, left_on="start", right_on="w_start", by="contig", strategy="backward")
         # every window-derived field is nulled together outside containment, so a bin can
         # never carry a PC coordinate without a cluster or vice versa
         .with_columns(pl.when(inside).then(pl.col("cluster")).otherwise(None).alias("cluster"),
                       pl.when(inside).then(pl.col("score")).otherwise(None).alias("score"),
                       pl.when(inside).then(pl.col("pc1")).otherwise(None).alias("pc1"),
                       pl.when(inside).then(pl.col("pc2")).otherwise(None).alias("pc2"),
                       pl.when(inside).then(pl.col("w_start")).otherwise(None).alias("w_start"),
                       pl.when(inside).then(pl.col("w_end")).otherwise(None).alias("w_end")))

n_lab = j.filter(pl.col("cluster").is_not_null()).height
print(f"[{ASM}] bins with an ancestry call: {n_lab:,} / {j.height:,} ({100*n_lab/j.height:.1f}%)")

# ---- motif-derived indicators, reference track, joined on the same bins ----
mot = pl.read_parquet(f"{PKT}/{ASM}.motifs.parquet",
                      columns=["coordinate_system", "contig", "start", "motif", "motif_family"])
mot = (mot.filter(pl.col("coordinate_system") == "reference")
          .select("contig", "start",
                  (pl.col("motif") != "simple").cast(pl.Int8).alias("is_distorted"),
                  (pl.col("motif_family").is_in(["strong", "structural_relocation"]))
                    .cast(pl.Int8).alias("is_strong")))
j = j.join(mot, on=["contig", "start"], how="left")
n_mot = j.filter(pl.col("is_distorted").is_not_null()).height
print(f"[{ASM}] bins with a motif call: {n_mot:,} / {j.height:,}", flush=True)

out = f"{OUT}/{ASM}.pclai_metrics.parquet"
(j.select(["contig", "start", "end", "cluster", "score", "pc1", "pc2", "w_start", "w_end",
           "is_definitional"] + METRICS + MOTIF_INDICATORS)
  .with_columns(pl.lit(ASM).alias("assembly"))
  .write_parquet(out))
n_pc = j.filter(pl.col("pc1").is_not_null()).height
print(f"[{ASM}] bins with a PC coordinate: {n_pc:,} (must equal the ancestry-call count "
      f"{n_lab:,}: {'OK' if n_pc == n_lab else 'MISMATCH'})", flush=True)
print(f"[{ASM}] -> {out}")
