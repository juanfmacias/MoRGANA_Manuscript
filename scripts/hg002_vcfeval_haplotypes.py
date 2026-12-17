"""Per-HAPLOTYPE view of the HG002 vcfeval TP/FP/FN vs distortion (Juan, 2026-09-12: "yes do the
per-haplotype view"), on the outputs of hg002_vcfeval_bins.py and the four class tables.

The diploid stitch is what a pooled-read caller sees, but the transport graph was built per haplotype
(HG002_mat, HG002_pat = hg002v1.1 mat/pat, the SAME T2T-Q100 v1.1 assembly the v5.0q truth is dipcall'd
from), and the per-bin join showed FN 8x higher on bins whose diploid label is simple but one haplotype is
distorted. Three views, autosomes (mat carries chrX, pat chrY; the truth is haploid there):
  H1  rates by haplotype x that haplotype's motif x status          (vcfeval_hap_by_motif.tsv)
  H2  rates by the JOINT haplotype class (both / mat only / pat only / neither distorted_ok), crossed with
      the diploid class                                              (vcfeval_hap_joint.tsv)
  H3  phase-aware, truth records only (fn + tp_baseline): the v5.0q GT is phased hap1|hap2 from dipcall;
      PHASE_HAP1 below says which of mat/pat is hap1 (settled from the dipcall hap BAMs' query names, see
      ELN). For phased hets the ALT sits on ONE haplotype: FN rate when the CARRIER haplotype is distorted
      vs when only the OTHER haplotype is distorted, vs both, vs neither. hom_alt and 1|2 hets carry ALT on
      both haplotypes and are reported as their own groups. FP cannot be phased (DV calls are unphased).
                                                                     (vcfeval_hap_carrier.tsv)
Per-haplotype metric deciles (mat_/pat_ ref_align_*) already sit in vcfeval_by_metric_decile.tsv.
Rates pooled (sum/sum), null when the denominator is empty. Haplotype dist_class per bin from that
haplotype's reference motif + status: distorted_ok / distorted_nosource / simple / no_row.
Usage: hg002_vcfeval_haplotypes.py
"""
import polars as pl

BIN = 1000
MOT = "/scratch/twlab/Juan/GOSSAMER_Data/hg002"
RUN = f"{MOT}/vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar"
VAR = f"{MOT}/vcfeval/variants"
ANA = f"{RUN}/analysis"
KEY = ["chrom", "bin_start"]
HAPS = ("mat", "pat")
PHASE_HAP1 = "pat"   # dipcall hap1 = the assembly given as -1; set from the hap1.bam query names (ELN)
PHASE_HAP2 = "mat" if PHASE_HAP1 == "pat" else "pat"


def rate(num, den):
    return pl.when(den > 0).then(num / den)


def hap_class(prefix):
    m, s = pl.col(f"{prefix}_motif"), pl.col(f"{prefix}_status")
    return (pl.when(m.is_null()).then(pl.lit("no_row")).when(m == "simple").then(pl.lit("simple"))
              .when(s == "ok").then(pl.lit("distorted_ok")).otherwise(pl.lit("distorted_nosource")).alias(f"{prefix}_class"))


# ---------------------------------------------------------------- per-bin table + haplotype status
COUNTS = ["n_tp", "n_fp", "n_fn", "n_tp_baseline", "n_fn_at_fp_pos", "n_tp_snv", "n_fp_snv", "n_fn_snv", "n_tp_baseline_snv"]
bins = pl.read_parquet(f"{RUN}/HG002.vcfeval.bins.parquet", columns=KEY + ["scope", "dist_class", "conf_bp", "mat_motif", "pat_motif"] + COUNTS)
for h in HAPS:
    st = (pl.read_parquet(f"{MOT}/HG002_{h}.motifs.parquet", columns=["coordinate_system", "contig", "start", "status"])
            .filter(pl.col("coordinate_system") == "reference").select("contig", "start", "status")
            .rename({"contig": "chrom", "start": "bin_start", "status": f"{h}_status"}))
    assert st.group_by(KEY).len().filter(pl.col("len") > 1).height == 0
    bins = bins.join(st, on=KEY, how="left")
bins = bins.with_columns(hap_class("mat"), hap_class("pat"))
auto = bins.filter(pl.col("scope") == "autosomes")
print(f"bins {bins.height:,}; autosomes {auto.height:,}", flush=True)
with pl.Config(tbl_rows=30):
    print(auto.group_by("mat_class", "pat_class").len().sort("len", descending=True), flush=True)

AGG = [pl.len().alias("n_bins")] + [pl.col(c).sum() for c in COUNTS]
RATES = [rate(pl.col("n_fp"), pl.col("n_tp") + pl.col("n_fp")).alias("fp_rate"),
         rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"),
         rate(pl.col("n_fn") - pl.col("n_fn_at_fp_pos"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate_missed"),
         rate(pl.col("n_fp_snv"), pl.col("n_tp_snv") + pl.col("n_fp_snv")).alias("fp_rate_snv"),
         rate(pl.col("n_fn_snv"), pl.col("n_tp_baseline_snv") + pl.col("n_fn_snv")).alias("fn_rate_snv")]
tot = auto.select(AGG).with_columns(RATES)
FP0, FN0 = tot["fp_rate"][0], tot["fn_rate"][0]
RATIOS = [(pl.col("fp_rate") / FP0).alias("fp_rate_ratio"), (pl.col("fn_rate") / FN0).alias("fn_rate_ratio")]
print(f"autosome universe: fp_rate {FP0:.5f} fn_rate {FN0:.5f}", flush=True)

# H1. by haplotype x motif x status
rows = []
for h in HAPS:
    t = (auto.group_by(f"{h}_motif", f"{h}_status").agg(AGG).with_columns(RATES).with_columns(RATIOS)
             .rename({f"{h}_motif": "motif", f"{h}_status": "status"}).with_columns(pl.lit(h).alias("haplotype")))
    rows.append(t)
h1 = (pl.concat(rows, how="diagonal").with_columns(pl.col("motif").fill_null("no_row"), pl.col("status").fill_null("no_row"))
        .sort(["haplotype", "fn_rate"], descending=[False, True], nulls_last=True))
h1.write_csv(f"{ANA}/vcfeval_hap_by_motif.tsv", separator="\t")

# H2. joint haplotype class x diploid class
joint = (pl.when((pl.col("mat_class") == "distorted_ok") & (pl.col("pat_class") == "distorted_ok")).then(pl.lit("both_distorted"))
           .when((pl.col("mat_class") == "distorted_ok") & (pl.col("pat_class") == "simple")).then(pl.lit("mat_only"))
           .when((pl.col("pat_class") == "distorted_ok") & (pl.col("mat_class") == "simple")).then(pl.lit("pat_only"))
           .when((pl.col("mat_class") == "simple") & (pl.col("pat_class") == "simple")).then(pl.lit("neither"))
           .otherwise(pl.lit("other_nosource_or_norow")).alias("joint_class"))
auto = auto.with_columns(joint)
h2 = pl.concat([auto.group_by("joint_class").agg(AGG).with_columns(RATES).with_columns(RATIOS).with_columns(pl.lit("all").alias("dist_class")),
                auto.group_by("joint_class", "dist_class").agg(AGG).with_columns(RATES).with_columns(RATIOS)], how="diagonal")
h2 = h2.select(["joint_class", "dist_class"] + [c for c in h2.columns if c not in ("joint_class", "dist_class")]).sort(["dist_class", "joint_class"])
h2.write_csv(f"{ANA}/vcfeval_hap_joint.tsv", separator="\t")

# H3. phase-aware carrier view on truth records (fn + tp_baseline), autosomes
cols = ["chrom", "bin_start", "GT", "zygosity", "is_snv", "motif", "status", "mat_motif", "mat_status", "pat_motif", "pat_status", "vcfeval_class"]
tr = pl.concat([pl.read_parquet(f"{VAR}/HG002.vcfeval.fn.parquet", columns=cols), pl.read_parquet(f"{VAR}/HG002.vcfeval.tp-baseline.parquet", columns=cols)])
tr = tr.filter(~pl.col("chrom").is_in(["chrX", "chrY"])).with_columns(hap_class("mat"), hap_class("pat"))
tr = tr.join(bins.select(KEY + ["scope"]), on=KEY, how="inner")   # universe bins only (PAR excluded by chrom filter anyway)
g = pl.col("GT").cast(pl.Utf8)
phased = g.str.contains(r"\|")
a1, a2 = g.str.split("|").list.first(), g.str.split("|").list.last()
carrier = (pl.when(~phased | pl.col("zygosity").is_in(["hap_alt", "hap_ref", "other"])).then(pl.lit("unphased_or_haploid"))
             .when((a1 != "0") & (a2 != "0")).then(pl.lit("both_haplotypes"))            # hom_alt, 1|2
             .when(a1 != "0").then(pl.lit(PHASE_HAP1)).when(a2 != "0").then(pl.lit(PHASE_HAP2))
             .otherwise(pl.lit("no_alt")).alias("carrier"))
tr = tr.with_columns(carrier)
tr = tr.with_columns(
    pl.when(pl.col("carrier").is_in(list(HAPS)))
      .then(pl.when(pl.col("carrier") == "mat").then(pl.col("mat_class")).otherwise(pl.col("pat_class"))).alias("carrier_class"),
    pl.when(pl.col("carrier").is_in(list(HAPS)))
      .then(pl.when(pl.col("carrier") == "mat").then(pl.col("pat_class")).otherwise(pl.col("mat_class"))).alias("other_class"))
pattern = (pl.when(pl.col("carrier") == "both_haplotypes").then(
               pl.when((pl.col("mat_class") == "distorted_ok") & (pl.col("pat_class") == "distorted_ok")).then(pl.lit("both_carry:both_distorted"))
                 .when((pl.col("mat_class") == "distorted_ok") | (pl.col("pat_class") == "distorted_ok")).then(pl.lit("both_carry:one_distorted"))
                 .when((pl.col("mat_class") == "simple") & (pl.col("pat_class") == "simple")).then(pl.lit("both_carry:neither"))
                 .otherwise(pl.lit("both_carry:other")))
             .when(pl.col("carrier").is_in(list(HAPS))).then(
               pl.when((pl.col("carrier_class") == "distorted_ok") & (pl.col("other_class") == "distorted_ok")).then(pl.lit("het:both_distorted"))
                 .when((pl.col("carrier_class") == "distorted_ok") & (pl.col("other_class") == "simple")).then(pl.lit("het:carrier_distorted_only"))
                 .when((pl.col("carrier_class") == "simple") & (pl.col("other_class") == "distorted_ok")).then(pl.lit("het:other_distorted_only"))
                 .when((pl.col("carrier_class") == "simple") & (pl.col("other_class") == "simple")).then(pl.lit("het:neither"))
                 .otherwise(pl.lit("het:other")))
             .otherwise(pl.lit("unphased_or_haploid")).alias("pattern"))
tr = tr.with_columns(pattern)
print("carrier assignment:", tr.group_by("carrier").len().sort("len", descending=True).to_dicts(), flush=True)
h3 = (tr.group_by("pattern", "is_snv", "vcfeval_class").len().pivot(values="len", index=["pattern", "is_snv"], on="vcfeval_class"))
for c in ("fn", "tp_baseline"):
    if c not in h3.columns:
        h3 = h3.with_columns(pl.lit(0).alias(c))
h3 = (h3.with_columns(pl.col("fn").fill_null(0).alias("n_fn"), pl.col("tp_baseline").fill_null(0).alias("n_tp_baseline")).drop(["fn", "tp_baseline"])
        .with_columns(rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate")))
h3all = (tr.group_by("pattern", "vcfeval_class").len().pivot(values="len", index="pattern", on="vcfeval_class"))
for c in ("fn", "tp_baseline"):
    if c not in h3all.columns:
        h3all = h3all.with_columns(pl.lit(0).alias(c))
h3all = (h3all.with_columns(pl.col("fn").fill_null(0).alias("n_fn"), pl.col("tp_baseline").fill_null(0).alias("n_tp_baseline")).drop(["fn", "tp_baseline"])
              .with_columns(rate(pl.col("n_fn"), pl.col("n_tp_baseline") + pl.col("n_fn")).alias("fn_rate"), pl.lit(None, dtype=pl.Boolean).alias("is_snv")))
h3 = pl.concat([h3all.select(h3.columns), h3], how="diagonal").with_columns(pl.lit(f"hap1={PHASE_HAP1}").alias("phase_order")).sort(["is_snv", "pattern"], nulls_last=False)
h3.write_csv(f"{ANA}/vcfeval_hap_carrier.tsv", separator="\t")

with pl.Config(tbl_rows=60, tbl_width_chars=200, float_precision=5):
    print("\n=== H1 by haplotype x motif x status (autosomes) ===")
    print(h1.select("haplotype", "motif", "status", "n_bins", "n_tp", "n_fp", "n_fn", "fp_rate", "fn_rate", "fn_rate_missed", "fp_rate_ratio", "fn_rate_ratio"))
    print("\n=== H2 joint haplotype class x diploid class ===")
    print(h2.select("dist_class", "joint_class", "n_bins", "n_tp", "n_fp", "n_fn", "n_tp_baseline", "fp_rate", "fn_rate", "fn_rate_missed", "fp_rate_ratio", "fn_rate_ratio"))
    print(f"\n=== H3 phase-aware carrier view (truth records; hap1 = {PHASE_HAP1}) ===")
    print(h3.select("is_snv", "pattern", "n_fn", "n_tp_baseline", "fn_rate"))
