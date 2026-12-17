"""Attach HG002 distortion + GIAB strata to one rtg vcfeval class (tp / fp / fn / tp-baseline).

The vcfeval split files (hg002/vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar/) are unmodified records: tp and fp
in the DeepVariant calls' representation, fn and tp-baseline in the GIAB truth's. Each class gets the
SAME treatment the truth set got in hg002_variants.py / hg002_variant_strata.py: diploid-stitch motif
as the primary track (a caller works from pooled mat+pat reads), mat_/pat_ attribution, 1 kb GRCh38 bin
join, and the exact point-in-interval GIAB stratum flags. Nothing is recomputed: the diploid motifs are
read from hg002/HG002_diploid.motifs.parquet.

Usage: hg002_vcfeval_variants.py <class>      class in tp | fp | fn | tp-baseline
EMITS  hg002/vcfeval/variants/HG002.vcfeval.<class>.parquet   one row per record, + vcfeval_class
"""
import os
import sys

import polars as pl

from gossamer import variants as V

BIN = 1000
CLS = sys.argv[1]
assert CLS in ("tp", "fp", "fn", "tp-baseline"), CLS
MOT = "/scratch/twlab/Juan/GOSSAMER_Data/hg002"
# the rtg run itself is a MoRGANA-side artefact and lives under MoRGANA_Data (Juan, 2026-09-12); the
# GOSSAMER per-record tables it feeds stay under GOSSAMER_Data
RUN = "/scratch/twlab/Juan/MoRGANA_Data/Benchmarking_Samples/HG002_vcfeval/hiseqx_dv1.0_vs_v5.0q_smvar"
OUT = f"{MOT}/vcfeval/variants"
GIAB = "/ref/twlab/data/Common_References/GIAB_v3.6_genome_stratifications/GRCh38@all"
STRATA = [  # identical list to hg002_variant_strata.py
    ("Union", "GRCh38_alldifficultregions", "alldifficult"),
    ("Union", "GRCh38_alllowmapandsegdupregions", "lowmap_or_segdup"),
    ("Mappability", "GRCh38_lowmappabilityall", "lowmappability"),
    ("SegmentalDuplications", "GRCh38_segdups", "segdups"),
    ("SegmentalDuplications", "GRCh38_segdups_gt10kb", "segdups_gt10kb"),
    ("OtherDifficult", "GRCh38_MHC", "MHC"),
    ("OtherDifficult", "GRCh38_KIR", "KIR"),
    ("OtherDifficult", "GRCh38_VDJ", "VDJ"),
    ("OtherDifficult", "GRCh38_L1H_gt500", "L1H_gt500"),
    ("LowComplexity", "GRCh38_AllTandemRepeats", "tandemrepeats"),
    ("LowComplexity", "GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5", "homopolymers"),
    ("GCcontent", "GRCh38_gc85_slop50", "gc85"),
    ("GCcontent", "GRCh38_gc15_slop50", "gc15"),
]
os.makedirs(OUT, exist_ok=True)

diploid = pl.read_parquet(f"{MOT}/HG002_diploid.motifs.parquet")
ref = diploid.filter(pl.col("coordinate_system") == "reference")
dup = ref.group_by("contig", "start").len().filter(pl.col("len") > 1).height
assert dup == 0, f"diploid reference rows with >1 row per bin: {dup}"
mat = pl.read_parquet(f"{MOT}/HG002_mat.motifs.parquet")
pat = pl.read_parquet(f"{MOT}/HG002_pat.motifs.parquet")
for name, t in (("mat", mat), ("pat", pat)):  # annotate_variants is one-row-in/one-row-out only if every right side is unique per bin
    d = t.filter(pl.col("coordinate_system") == "reference").group_by("contig", "start").len().filter(pl.col("len") > 1).height
    assert d == 0, f"{name} reference rows with >1 row per bin: {d}"

vdf = V.read_vcf(f"{RUN}/{CLS}.vcf.gz")
print(f"[{CLS}] {vdf.height:,} records", flush=True)
ann = V.annotate_variants(vdf, {"": diploid, "mat": mat, "pat": pat}, bin_size=BIN)

beds = {}
for cat, name, short in STRATA:
    p = f"{GIAB}/{cat}/{name}.bed.gz"
    if not os.path.exists(p):
        print(f"  MISSING {name}", flush=True); continue
    beds[short] = pl.read_csv(p, separator="\t", has_header=False, comment_prefix="#",
                              new_columns=["chrom", "start", "end"], infer_schema_length=0
                              ).select("chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64))
ann = V.bed_membership_flags(ann, beds)

assert ann.height == vdf.height, (ann.height, vdf.height)  # one row in, one row out
# zygosity from the allele list (refines the truth-set rule, which sent multi-allelic hets like 1|2 to "other"):
#   haploid GT (truth on male X/Y): hap_ref / hap_alt; diploid: het (a REF allele), hom_alt (two equal ALT),
#   het_alt (two different ALT alleles); "other" only for no-calls
g = pl.col("GT").cast(pl.Utf8).str.replace_all(r"\|", "/")
al = g.str.split("/")
all_alts = pl.col("alt").str.split(",")
real_alts = all_alts.list.eval(pl.element().filter(pl.element() != "*"))
ann = ann.with_columns(
    pl.lit(CLS.replace("-", "_")).alias("vcfeval_class"),
    pl.when(al.list.len() == 1).then(pl.when(g == "0").then(pl.lit("hap_ref")).when(g == ".").then(pl.lit("other")).otherwise(pl.lit("hap_alt")))
      .when(al.list.contains(".")).then(pl.lit("other"))
      .when(al.list.contains("0")).then(pl.lit("het"))
      .when(al.list.first() == al.list.last()).then(pl.lit("hom_alt"))
      .otherwise(pl.lit("het_alt")).alias("zygosity"),
    # SNV = 1 bp REF and every REAL ALT allele 1 bp, after dropping the "*" spanning-deletion marker (a truth
    # SNV under a deletion on the other haplotype is written REF A, ALT T,* and IS an SNV); has_star and
    # is_multiallelic are carried so representation effects can be seen per class
    ((pl.col("ref").str.len_chars() == 1) & (real_alts.list.len() > 0)
     & real_alts.list.eval(pl.element().str.len_chars() == 1).list.all()).alias("is_snv"),
    all_alts.list.contains("*").alias("has_star"),
    (all_alts.list.len() > 1).alias("is_multiallelic"))

out = f"{OUT}/HG002.vcfeval.{CLS}.parquet"
ann.write_parquet(out)
a = ann.filter(pl.col("motif").is_not_null())
dist = a.filter(pl.col("motif") != "simple").height
print(f"[{CLS}] wrote {ann.height:,} rows -> {out}; {a.height:,} on an annotated diploid bin, "
      f"{dist:,} ({dist / max(a.height, 1) * 100:.2f}%) on a DISTORTED bin", flush=True)
with pl.Config(tbl_rows=20):
    print(a.group_by("motif").len().sort("len", descending=True), flush=True)
    print(ann.group_by("zygosity", "is_snv").len().sort("len", descending=True), flush=True)
