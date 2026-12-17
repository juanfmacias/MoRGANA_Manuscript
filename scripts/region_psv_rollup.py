"""Roll up per-haplotype PSV alleles: at each position where GRCh38's two copies differ, which allele
does each haplotype carry -- the chr16 (A) base, the chr13 (B) base, or something else -- by pCLAI
cluster and by read-flow mode. Also: every SNV vs GRCh38 in the window, by cluster, whether or not
it is a PSV.

Inputs: <parts_dir>/*.tsv from region_psv_alleles.py, the PSV table from region_psv_ref.py, the
subgraph roll-up's haplotypes.tsv (cluster + leak fraction per haplotype).

EMITS <out_prefix>.psv_alleles.tsv (haplotype x PSV, long), <out_prefix>.psv_by_cluster.tsv,
      <out_prefix>.snv_by_cluster.tsv, <out_prefix>.haplotype_psv.tsv (per haplotype: n PSVs with B allele, leak, mode),
      and (2026-09-12) <out_prefix>.psv_indels.tsv (haplotype x indel PSV: state B if the haplotype carries the paralog's
      insertion/deletion at that position (placement tolerance 5 bp, length tolerance 10%), A if it does not, other if
      it carries a different indel there) and <out_prefix>.hap_indels.tsv (every indel each haplotype carries vs GRCh38
      in the window, long)
Usage: region_psv_rollup.py <parts_dir> <psv.tsv> <haplotypes.tsv> <out_prefix> [--leak-col frac_other_chrom] [--mode-threshold 0.025]
  --leak-col        column of haplotypes.tsv (source side, donor2ref) that carries the read-flow leak: frac_other_chrom
                    for a paralog on another chromosome (IQCK), frac_off_locus / frac_same_chrom_off for one on the same
                    chromosome (SORD -> SORD2P, 2026-09-12)
  --mode-threshold  leak fraction splitting the high / low read-flow modes (IQCK 0.025; read it off the per-haplotype
                    distribution of the locus, never copy it)
"""
import glob
import sys

import polars as pl

PARTS, PSV, HAP, OUT = sys.argv[1].rstrip("/"), sys.argv[2], sys.argv[3], sys.argv[4]
LEAK_COL = sys.argv[sys.argv.index("--leak-col") + 1] if "--leak-col" in sys.argv else "frac_other_chrom"
MODE_T = float(sys.argv[sys.argv.index("--mode-threshold") + 1]) if "--mode-threshold" in sys.argv else 0.025
psv = pl.read_csv(PSV, separator="\t").filter(pl.col("type") == "snv").select("pos0", "A_allele", "B_allele")
parts = pl.concat([pl.read_csv(f, separator="\t", schema_overrides={"allele": pl.Utf8, "ref": pl.Utf8, "alt": pl.Utf8})
                   for f in sorted(glob.glob(f"{PARTS}/*.tsv"))], how="vertical_relaxed")
hap = (pl.read_csv(HAP, separator="\t").filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref"))
         .select("assembly", "cluster", pl.col(LEAK_COL).fill_null(0.0).alias("leak_frac"))
         .with_columns(pl.when(pl.col("leak_frac") >= MODE_T).then(pl.lit("high")).otherwise(pl.lit("low")).alias("mode")))
print(f"{parts['assembly'].n_unique()} haplotypes; {psv.height} SNV PSVs; leak column {LEAK_COL}, mode threshold {MODE_T}; "
      f"modes: {hap.group_by('mode').len().to_dicts()}")
LABELS_PRESENT = [c for c in hap["cluster"].drop_nulls().unique().to_list()]

# indel PSVs: which haplotypes carry the paralog's insertion / deletion (placement may differ by a few bp between the
# B-vs-A alignment and each haplotype's asm10 alignment, and lengths by a base or two in repeats)
ipsv = (pl.read_csv(PSV, separator="\t").filter(pl.col("type") != "snv")
          .with_columns(pl.when(pl.col("type") == "del").then(pl.col("A_allele").str.len_chars()).otherwise(pl.col("B_allele").str.len_chars()).alias("psv_len")))
hind = parts.filter(pl.col("type").is_in(["ins", "del"])).select("assembly", pl.col("pos0").alias("hpos"), pl.col("type").alias("htype"),
                                                                 pl.col("allele").cast(pl.Int64).alias("hlen"), "ref", "alt")
hind.write_csv(f"{OUT}.hap_indels.tsv", separator="\t")
allh = hap.select("assembly", "cluster", "mode")
cand = (ipsv.select("pos0", "type", "psv_len").join(hind, how="cross")
            .filter((pl.col("hpos") - pl.col("pos0")).abs() <= 5)
            .with_columns(((pl.col("htype") == pl.col("type")) & ((pl.col("hlen") - pl.col("psv_len")).abs() <= pl.max_horizontal(pl.lit(2), 0.1 * pl.col("psv_len")))).alias("same"))
            .group_by("assembly", "pos0", "type", "psv_len").agg(pl.col("same").any().alias("same"), pl.len().alias("n_events")))
ind_state = (ipsv.select("pos0", "type", "psv_len").join(allh, how="cross")
                 .join(cand, on=["assembly", "pos0", "type", "psv_len"], how="left")
                 .with_columns(pl.when(pl.col("same") == True).then(pl.lit("B")).when(pl.col("n_events").is_null()).then(pl.lit("A")).otherwise(pl.lit("other")).alias("state"))
                 .drop("same", "n_events").sort(["pos0", "assembly"]))
ind_state.write_csv(f"{OUT}.psv_indels.tsv", separator="\t")
with pl.Config(tbl_rows=80, tbl_width_chars=200, float_precision=2):
    print(f"\nindel PSVs: {ipsv.height}; per site the share of haplotypes carrying the paralog's indel (state B), by cluster:")
    print(ind_state.group_by("pos0", "type", "psv_len", "cluster").agg((pl.col("state") == "B").mean().alias("B_share"), pl.len().alias("n"))
                   .pivot(values="B_share", index=["pos0", "type", "psv_len"], on="cluster", aggregate_function="first").sort("pos0")
                   .filter(pl.any_horizontal([pl.col(c) >= 0.02 for c in [l for l in LABELS_PRESENT]])))

al = (parts.filter(pl.col("type") == "psv").join(psv, on="pos0", how="inner").join(hap, on="assembly", how="left")
           .with_columns(pl.when(pl.col("allele") == "=").then(pl.lit("A"))
                           .when(pl.col("allele") == pl.col("B_allele")).then(pl.lit("B"))
                           .when(pl.col("allele") == "NA").then(pl.lit("NA"))
                           .otherwise(pl.lit("other")).alias("carries")))
al.write_csv(f"{OUT}.psv_alleles.tsv", separator="\t")

byc = (al.group_by("pos0", "A_allele", "B_allele", "cluster")
         .agg(pl.len().alias("n"), (pl.col("carries") == "B").sum().alias("n_B"), (pl.col("carries") == "A").sum().alias("n_A"),
              (pl.col("carries") == "other").sum().alias("n_other"), (pl.col("carries") == "NA").sum().alias("n_NA"))
         .with_columns((pl.col("n_B") / (pl.col("n_A") + pl.col("n_B") + pl.col("n_other")).clip(1)).alias("B_freq"))
         .sort(["pos0", "cluster"]))
byc.write_csv(f"{OUT}.psv_by_cluster.tsv", separator="\t")
wide = byc.pivot(values="B_freq", index=["pos0", "A_allele", "B_allele"], on="cluster", aggregate_function="first").sort("pos0")
bym = (al.group_by("pos0", "mode").agg((pl.col("carries") == "B").sum().alias("n_B"), pl.len().alias("n"))
         .with_columns((pl.col("n_B") / pl.col("n")).alias("B_freq")).pivot(values="B_freq", index="pos0", on="mode", aggregate_function="first"))
wide = wide.join(bym, on="pos0", how="left").with_columns((pl.col("pos0") // 1000 * 1000).alias("bin"))
with pl.Config(tbl_rows=200, tbl_width_chars=220, float_precision=2):
    print("\nPSV positions (GRCh38, A coordinates): frequency of the paralog (B) allele per cluster, and per read-flow mode:")
    print(wide)

per = (al.group_by("assembly", "cluster", "mode", "leak_frac")
         .agg((pl.col("carries") == "B").sum().alias("n_psv_B"), (pl.col("carries") == "A").sum().alias("n_psv_A"),
              (pl.col("carries") == "other").sum().alias("n_psv_other"), (pl.col("carries") == "NA").sum().alias("n_psv_NA"))
         .sort(["n_psv_B", "leak_frac"], descending=[True, True]))
per.write_csv(f"{OUT}.haplotype_psv.tsv", separator="\t")
with pl.Config(tbl_rows=30, tbl_width_chars=200, float_precision=3):
    print("\nper haplotype: number of PSV sites carrying the paralog (B) allele, by cluster x mode:")
    print(per.group_by("cluster", "mode").agg(pl.len().alias("n_hap"), pl.col("n_psv_B").median().alias("n_psv_B_q50"),
                                              pl.col("n_psv_B").min().alias("min"), pl.col("n_psv_B").max().alias("max"),
                                              pl.col("leak_frac").median().alias("leak_q50")).sort(["cluster", "mode"]))
    print("\nleak fraction vs number of paralog (B) alleles carried (all haplotypes):")
    print(per.group_by("n_psv_B").agg(pl.len().alias("n_hap"), pl.col("leak_frac").median().alias("leak_q50"),
                                      pl.col("leak_frac").quantile(0.1).alias("leak_q10"), pl.col("leak_frac").quantile(0.9).alias("leak_q90"),
                                      (pl.col("mode") == "high").sum().alias("n_high")).sort("n_psv_B"))

snv = (parts.filter(pl.col("type") == "snv").join(hap, on="assembly", how="left")
            .group_by("pos0", "ref", "alt", "cluster").agg(pl.len().alias("n_carriers")))
nh = hap.group_by("cluster").agg(pl.len().alias("n_hap"))
snv = (snv.join(nh, on="cluster", how="left").with_columns((pl.col("n_carriers") / pl.col("n_hap")).alias("freq"))
          .with_columns(pl.col("pos0").is_in(psv["pos0"].to_list()).alias("is_psv")))
snv.write_csv(f"{OUT}.snv_by_cluster.tsv", separator="\t")
snvw = (snv.pivot(values="freq", index=["pos0", "ref", "alt", "is_psv"], on="cluster", aggregate_function="first").sort("pos0")
           .with_columns((pl.col("pos0") // 1000 * 1000).alias("bin")))
with pl.Config(tbl_rows=300, tbl_width_chars=220, float_precision=2):
    print("\nALL SNVs vs GRCh38 (A) in the window carried by >= 5% of any cluster (is_psv marks positions where the paralog B differs from A):")
    cols = [c for c in snvw.columns if c.startswith("(")]
    print(snvw.filter(pl.any_horizontal([pl.col(c) >= 0.05 for c in cols])))
