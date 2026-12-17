"""P/LP variants that are BOTH close to distortion at 250 bp AND in an ancestry-differentiated locus.

Juan, 2026-09-18: "I was hoping for one that is also population differentiated".

This is deliberately a HYBRID of two grids, because the two questions live at different resolutions and neither
can answer the other:

  250 bp, ONE haplotype (HG002_mat)  -> is the variant actually close to the distortion, rather than merely
                                        sharing a kilobase with it. The 1 kb call churns ~30 % against this.
  1 kb, 456-haplotype cohort         -> does the locus differentiate across pCLAI clusters. D_ST needs the
                                        cohort; a single haplotype has no ancestry signal at any bin size.

So a row here means: HG002_mat's own 250 bp interval containing this variant is distorted, AND the kilobase it
sits in is ancestry-differentiated across the cohort. The differentiation is a statement about the KILOBASE and
the fine grid cannot sharpen it — that would need the cohort re-run at 250 bp.

`ancestry-differentiated` is the ruled definition: q_bh < 0.05 on the presence permutation null AND cohort
recurrence n_nonsimple >= 24 of 464. The q alone admits loci carried by a handful of co-clustered haplotypes, so
the count floor is not optional, and the floor is the COHORT count (464), never the D_ST arm's (456).

EMITS <out>/clinvar_fine_x_dst.tsv  one row per P/LP record meeting both, with the fine-grid motif and its
                                    leakage/contamination, the kilobase's D_ST, q, recurrence and per-cluster
                                    %distorted for spot checks
      <out>/clinvar_fine_x_dst.counts.tsv  the 2x2: fine-distorted x differentiated, by class

Usage: clinvar_fine_x_dst.py <plp.tsv> <packet_with_cohort> <out_dir> [--q 0.05] [--floor 24]
"""
import os
import resource
import sys

import polars as pl

PLP, COH, OUT = sys.argv[1], sys.argv[2].rstrip("/"), sys.argv[3].rstrip("/")
Q = float(sys.argv[sys.argv.index("--q") + 1]) if "--q" in sys.argv else 0.05
FLOOR = int(sys.argv[sys.argv.index("--floor") + 1]) if "--floor" in sys.argv else 24
os.makedirs(OUT, exist_ok=True)
ANA = f"{COH}/analysis"
KEY = ["contig", "start"]

v = pl.read_csv(PLP, separator="\t", infer_schema_length=10000)
v = v.with_columns(((pl.col("pos") - 1) // 1000 * 1000).alias("start"))
print(f"P/LP in a distorted 250 bp bin: {v.height:,} records", flush=True)

dst = (pl.read_parquet(f"{ANA}/cohort.dst_is_distorted.parquet",
                       columns=KEY + ["n_hap", "frac_hap_distorted", "dst_presence", "invariance_presence"])
         .rename({"dst_presence": "dst_kb", "invariance_presence": "invariance_kb",
                  "n_hap": "n_hap_dst_arm", "frac_hap_distorted": "frac_hap_distorted_kb"}))
q = (pl.read_parquet(f"{ANA}/null/presence/cohort.dst_null.is_distorted.parquet", columns=KEY + ["q_bh"])
       .rename({"q_bh": "q_presence_kb"}))
rec = (pl.read_parquet(f"{COH}/cohort_recurrence.parquet", columns=KEY + ["n_assemblies", "n_simple"])
         .with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple_kb"))
         .drop("n_simple"))
pct = pl.read_parquet(f"{ANA}/cohort.pct_by_cluster.parquet")
pctw = (pct.pivot(values="pct_distorted", index=KEY, on="label", aggregate_function="first")
           .rename({c: f"pct_distorted.{c}" for c in pct["label"].unique().to_list()}))

v = (v.join(dst, on=KEY, how="left").join(q, on=KEY, how="left")
       .join(rec, on=KEY, how="left").join(pctw, on=KEY, how="left"))
v = v.with_columns((pl.col("q_presence_kb") < Q).fill_null(False).alias("q_sig_kb"),
                   (pl.col("n_nonsimple_kb") >= FLOOR).fill_null(False).alias("recurrent_kb"))
v = v.with_columns((pl.col("q_sig_kb") & pl.col("recurrent_kb")).alias("ancestry_differentiated_kb"))

hit = v.filter(pl.col("ancestry_differentiated_kb")).sort(["contig", "pos"])
pcols = [c for c in v.columns if c.startswith("pct_distorted.")]
keep = ["contig", "pos", "variation_id", "ref", "alt", "sig_class", "stars", "gene_symbol", "clnvc", "clndn",
        "bin_fine", "motif_fine", "leakage_fine", "contamination_fine", "motif_coarse",
        "start", "dst_kb", "q_presence_kb", "n_nonsimple_kb", "n_hap_dst_arm", "frac_hap_distorted_kb",
        "invariance_kb"] + pcols
hit.select([c for c in keep if c in hit.columns]).write_csv(f"{OUT}/clinvar_fine_x_dst.tsv", separator="\t")

counts = (v.group_by("sig_class")
            .agg(pl.len().alias("n_fine_distorted"),
                 pl.col("q_sig_kb").sum().alias("n_q_sig"),
                 pl.col("recurrent_kb").sum().alias("n_recurrent"),
                 pl.col("ancestry_differentiated_kb").sum().alias("n_both"),
                 (pl.col("ancestry_differentiated_kb") & (pl.col("stars") >= 2)).sum().alias("n_both_2star"))
            .sort("n_fine_distorted", descending=True))
counts.write_csv(f"{OUT}/clinvar_fine_x_dst.counts.tsv", separator="\t")

with pl.Config(tbl_rows=40, tbl_width_chars=220, float_precision=4, fmt_str_lengths=34):
    print(f"\n=== of the {v.height:,} P/LP in a distorted 250 bp bin, how many are also differentiated at 1 kb ===")
    print(counts)
    print(f"\n=== the {hit.height:,} that are both ===")
    print(hit.group_by("gene_symbol").agg(pl.len().alias("n"), pl.col("stars").max().alias("max_stars"))
             .sort("n", descending=True).head(20))
    print(hit.filter(pl.col("stars") >= 2).head(25)
             .select("contig", "pos", "gene_symbol", "sig_class", "stars", "motif_fine", "leakage_fine",
                     "dst_kb", "q_presence_kb", "n_nonsimple_kb"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GiB")
print(f"-> {OUT}/clinvar_fine_x_dst.tsv  and  .counts.tsv")
