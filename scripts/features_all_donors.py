"""The full feature-enrichment battery for one assembly, in ONE standardized output.

Every annotation source goes through the same path -- `features._bin_overlaps` then a join
to the reference-track motifs -- so genes, cCREs, repeats, CpG islands and the GIAB
stratifications all land in one tidy table with one schema. That is the point: a single
plotting path downstream rather than a bespoke reader per analysis.

Output: analysis/<assembly>.feature_enrichment.tsv, long format, one row per
(assembly, feature_set, feature_class):

    assembly  feature_set  feature_class  n_bins  pct_of_genome
    pct_distorted  enrichment  median_in_degree  frac_<motif>...

`enrichment` is pct_distorted divided by THIS assembly's own genome-wide rate, so it is
comparable across assemblies even though the baseline varies systematically by haplotype
(hap1 ~5.7%, hap2 ~5.3% -- hap1 carries chrY).

Sources, all local, none reconstructed:
  gene              GENCODE v37 basic, exon footprint grouped by gene_name
  cCRE              ENCODE SCREEN PLS/pELS/dELS (the set the MoRGANA poster used)
  repeat_class      UCSC hg38 RepeatMasker repClass
  repeat_subfamily  named repNames chosen for the age/length hypothesis
  CpG_island        UCSC cpgIslandExt
  GIAB              GIAB/GA4GH v3.6 stratifications, GRCh38@all -- an INDEPENDENT
                    definition of reference difficulty, built from mappability/segdup/
                    repeat analysis rather than from read transport, so agreement with
                    GOSSAMER is evidence rather than circularity.
"""
import os
import sys

import polars as pl

from gossamer import features as F

D = sys.argv[2] if len(sys.argv) > 2 else "/scratch/twlab/Juan/GOSSAMER_Data/all_donors"
OUT = f"{D}/analysis"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
# Relocated 2026-07-27: Juan archived unused HPRC_r2 dirs to /ref/twlab/data/HPRC/HPRC_r2
# (Minerva job 44051692, checksummed rsync). Same file, moved — not a substitute.
CGI = "/scratch/twlab/Juan/GOSSAMER_Data/refs/cpgIslandExt.hg38.sorted.bed.gz"
RMSK = "/scratch/twlab/genome/hg38/rmsk/rmsk_no_contig.txt"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
GIAB = "/ref/twlab/data/Common_References/GIAB_v3.6_genome_stratifications/GRCh38@all"
#: bin size must MATCH the packet being enriched. 1 kb for every short-read arm (the
#: default, unchanged); 100 kb for the HiFi long-read arms, where the packet itself is
#: binned at 100 kb and a 1 kb feature grid would not join to it. The feature sets are
#: intersected from the raw sources at this resolution, so nothing needs pre-building.
BIN = int(sys.argv[3]) if len(sys.argv) > 3 else 1000

GIAB_STRATA = [
    ("Union", "GRCh38_alldifficultregions"),
    ("Union", "GRCh38_alllowmapandsegdupregions"),
    ("Mappability", "GRCh38_lowmappabilityall"),
    ("Mappability", "GRCh38_nonunique_l100_m2_e1"),
    ("Mappability", "GRCh38_nonunique_l250_m0_e0"),
    ("SegmentalDuplications", "GRCh38_segdups"),
    ("SegmentalDuplications", "GRCh38_segdups_gt10kb"),
    ("OtherDifficult", "GRCh38_allOtherDifficultregions"),
    ("OtherDifficult", "GRCh38_collapsed_duplication_FP_regions"),
    ("OtherDifficult", "GRCh38_L1H_gt500"),
    ("OtherDifficult", "GRCh38_MHC"),
    ("OtherDifficult", "GRCh38_KIR"),
    ("OtherDifficult", "GRCh38_VDJ"),
    ("LowComplexity", "GRCh38_AllTandemRepeats"),
    ("LowComplexity", "GRCh38_AllTandemRepeats_le50bp_slop5"),
    ("LowComplexity", "GRCh38_AllTandemRepeats_51to200bp_slop5"),
    ("LowComplexity", "GRCh38_AllTandemRepeats_201to10000bp_slop5"),
    ("LowComplexity", "GRCh38_AllTandemRepeats_ge10001bp_slop5"),
    ("LowComplexity", "GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5"),
    ("GCcontent", "GRCh38_gc15_slop50"),
    ("GCcontent", "GRCh38_gc85_slop50"),
]
#: named subfamilies for the age/length hypothesis: young AND long distorts; young and
#: short (AluY) or long and ancient (L1ME1) does not.
SUBFAMILIES = ["L1HS", "L1PA2", "L1PA5", "L1PB1", "L1MA5", "L1ME1",
               "AluY", "AluSx", "AluJb", "AluJo",
               "SVA_A", "SVA_D", "SVA_F", "LTR5_Hs", "LTR5B",
               "ALR/Alpha", "BSR/Beta", "SST1", "THE1B", "MLT1A"]

asm = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

# Pass the motifs table WHOLE. enrich_features does its own coordinate filtering and
# needs `coordinate_system` to do it -- pre-filtering here and dropping the column is
# what broke job 43670498 on all 12 tasks.
mot = pl.read_parquet(f"{D}/{asm}.motifs.parquet",
                      columns=["coordinate_system", "contig", "start", "in_degree",
                               "motif"])
# metric DISTRIBUTIONS per class, not just the distorted fraction -- needed to draw a
# profile for classes that have no per-element table (repeats, GIAB strata).
ann = pl.read_parquet(f"{D}/{asm}.annotations.parquet",
                      columns=["coordinate_system", "contig", "start", "metric_name",
                               "metric_value", "numerator", "denominator"])



# scoring now lives in the package (features.enrich_features); this driver only
# assembles the (feature_set, feature_class, features) list and hands it over.
SETS = []
GROUPED = []   # (feature_set, features) scored by distinct feature_id in one pass


def emit(fset, fclass, feats):
    SETS.append((fset, fclass, feats))
    print(f'    queued {fset:18s} {fclass}', flush=True)


def bedish(df, name_col=None):
    return df.with_columns(
        (pl.col(name_col) if name_col else pl.lit("x")).alias("feature_id"),
        pl.lit(".").alias("strand")).select("feature_id", "chrom", "start", "end", "strand")


# `gene`/`all_genes` is the GENE BODY (locus incl. introns). It was built with the exon
# footprint and was therefore byte-identical to gene_part/exon across all 12 assemblies
# -- a mislabel, caught by the visualization agent.
emit("gene", "all_genes", F.load_features(GTF, feature="gene", group_by="gene_name"))

# gene PARTS. intron/utr5/utr3/promoter are derived -- GENCODE has no intron rows and
# does not label UTR ends. exon/CDS/UTR are small (median 87-449 bp), well under a 1 kb
# bin, so read these as class-level comparisons, not per element.
FAI = "/scratch/twlab/genome/hg38/hg38.fa.fai"
for _part, _feats in F.gene_subfeatures(GTF, group_by="gene_name",
                                        chrom_sizes=FAI).items():
    emit("gene_part", _part, _feats)

for cls in ("PLS", "pELS", "dELS"):
    emit("cCRE", cls, F.read_bed(f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz"))

raw = pl.read_csv(CGI, separator="\t", has_header=False, infer_schema_length=0)
emit("CpG_island", "cpgIslandExt", bedish(raw.select(
    pl.col("column_1").alias("chrom"), pl.col("column_2").cast(pl.Int64).alias("start"),
    pl.col("column_3").cast(pl.Int64).alias("end"))))

rm = (pl.read_csv(RMSK, separator="\t", has_header=False, infer_schema_length=0,
                  new_columns=[f"c{i}" for i in range(1, 18)])
        .select(pl.col("c6").alias("chrom"), pl.col("c7").cast(pl.Int64).alias("start"),
                pl.col("c8").cast(pl.Int64).alias("end"),
                pl.col("c11").alias("rep_name"), pl.col("c12").alias("rep_class")))
for cls in sorted(rm["rep_class"].unique().to_list()):
    sub = rm.filter(pl.col("rep_class") == cls)
    if sub.height >= 500:
        emit("repeat_class", cls, bedish(sub, "rep_name"))
# EVERY repeat subfamily with >=200 copies (1,184 of them), not a hand-picked list.
# Scored through the grouped path so the 2.8M-row motifs table is joined ONCE rather
# than 1,184 times.
SUBFAM = bedish(rm, "rep_name")
GROUPED.append(("repeat_subfamily", SUBFAM))

for cat, name in GIAB_STRATA:
    p = f"{GIAB}/{cat}/{name}.bed.gz"
    if not os.path.exists(p):
        print(f"    MISSING {cat}/{name}", flush=True)
        continue
    df = pl.read_csv(p, separator="\t", has_header=False, comment_prefix="#",
                     new_columns=["chrom", "start", "end"], infer_schema_length=0)
    emit("GIAB", name.replace("GRCh38_", ""), bedish(df.select(
        "chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64))))

# SMaHT's OWN regional difficulty categorization (parklab/SMaHT_Regional_Categorization) --
# a 3-tier partition of GRCh38 into easy/difficult/extreme. SMaHT-native, so the natural
# difficulty axis for this cohort; independent of GOSSAMER's transport measure.
SMAHT_DIFF = "/scratch/twlab/Juan/GOSSAMER_Data/refs/SMaHT_difficulty"
for tier in ("easy", "difficult", "extreme"):
    p = f"{SMAHT_DIFF}/SMaHT_{tier}_hg38.bed.gz"
    if not os.path.exists(p):
        print(f"    MISSING SMaHT_difficulty/{tier}", flush=True)
        continue
    df = pl.read_csv(p, separator="\t", has_header=False, comment_prefix="#",
                     new_columns=["chrom", "start", "end"], infer_schema_length=0)
    emit("SMaHT_difficulty", tier, bedish(df.select(
        "chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64))))

out = F.enrich_features(mot, SETS, assembly=asm, bin_size=BIN, annotations=ann)
for _fset, _feats in GROUPED:
    g = F.enrich_grouped(mot, _feats, feature_set=_fset, assembly=asm, bin_size=BIN,
                         annotations=ann, min_elements=200)
    print(f"    grouped {_fset:18s} {g.height} classes", flush=True)
    out = pl.concat([out, g], how="diagonal")
out.write_csv(f"{OUT}/{asm}.feature_enrichment.tsv", separator="\t")
print(f"[{asm}] {out.height} feature classes across {out['feature_set'].n_unique()} "
      f"sets -> {OUT}/{asm}.feature_enrichment.tsv", flush=True)
