"""MAPQ composition of the mass leaving for the main paralog, per SOURCE bin and pCLAI cluster.

If the cluster grading of the IQCK -> chr13 leak is read-identity level (cluster-1 reads matching
GRCh38's chr13 copy strictly better at particular positions), then at exactly the bins where
cluster 1 leaks more its misplaced mass should be MAPQ-mid (a strict preference) while other
clusters' misplaced mass at the same bins stays MAPQ0 (a tie), and at the bins where the clusters
leak alike the MAPQ profile should be alike too. This prints that table.

Usage: region_mapq_by_bin.py <edges.parquet> <haplotypes.tsv> <dest_chrom> <dest_lo> <dest_hi> <out_tsv>
"""
import sys

import polars as pl

E, H, DC, DLO, DHI, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
e = pl.read_parquet(E)
cl = (pl.read_csv(H, separator="\t").filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref"))
        .select("assembly", "cluster"))
src = (e.filter((pl.col("side") == "source") & (pl.col("arm") == "donor2ref") & pl.col("mate_start").is_not_null())
         .join(cl, on="assembly", how="left")
         .with_columns(pl.col("cluster").fill_null("nocall"))   # a null cluster name breaks the pivot
         .with_columns(((pl.col("mate_start") // 1000) * 1000).alias("ref_bin"),
                       ((pl.col("TargetChrom") == DC) & (pl.col("TargetStart") >= DLO) & (pl.col("TargetStart") < DHI)).alias("to_dest")))
per = (src.group_by("ref_bin", "cluster")
          .agg(pl.col("Count").sum().alias("bp_total"),
               pl.col("Count").filter(pl.col("to_dest")).sum().alias("bp_dest"),
               pl.col("Mapq0").filter(pl.col("to_dest")).sum().alias("d_mq0"),
               pl.col("MapqLow").filter(pl.col("to_dest")).sum().alias("d_mqlow"),
               pl.col("MapqMid").filter(pl.col("to_dest")).sum().alias("d_mqmid"),
               pl.col("MapqHigh").filter(pl.col("to_dest")).sum().alias("d_mqhigh"),
               pl.col("assembly").n_unique().alias("n_hap"))
          .with_columns((pl.col("bp_dest") / pl.col("bp_total")).alias("dest_frac"),
                        (pl.col("d_mq0") / pl.col("bp_dest")).alias("dest_mapq0_frac"),
                        (pl.col("d_mqmid") / pl.col("bp_dest")).alias("dest_mapqmid_frac"))
          .filter(pl.col("bp_dest") > 0).sort(["ref_bin", "cluster"]))
per.write_csv(OUT, separator="\t")
wide = (per.filter(pl.col("dest_frac") > 0.02)
           .pivot(values=["dest_frac", "dest_mapqmid_frac"], index="ref_bin", on="cluster", aggregate_function="first")
           .sort("ref_bin"))
with pl.Config(tbl_rows=40, tbl_width_chars=230, float_precision=3, tbl_cols=20):
    print(f"source bins with > 2% of their mass landing on {DC}:{DLO:,}-{DHI:,}; per cluster: fraction landing there, and MAPQ-mid share of that mass")
    print(wide)
print(f"-> {OUT}")
