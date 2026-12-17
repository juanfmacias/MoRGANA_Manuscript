"""Per-element distortion tables for one assembly: genes and cCREs.

The enrichment table (features_all_donors.py) answers "is this CLASS of feature
distorted". This answers "is THIS gene distorted", which is what you rank for GSEA.

Emitted per assembly into analysis/:
    <asm>.genes.distortion.parquet   + .tsv   (57k genes, small enough to keep text)
    <asm>.ccre.distortion.parquet             (1.7M elements -- parquet only; the TSV
                                               is 353 MB per assembly, 4.2 GB across 12)

Rank on the `__pooled` columns (sum numerator / sum denominator over the element's bins),
not `__mean`: a mean over bins lets one low-support bin dominate a long gene.

Filter `n_status_flagged == 0` before ranking on contamination. Bins with no syntenic
donor source score contamination 1.0 by construction and saturate the top of a descending
sort -- 751 of the 760 genes at exactly 1.0 are status-flagged. See MOTIFS.md §6.
"""
import os
import sys

import polars as pl

from gossamer import features as F

D = sys.argv[2] if len(sys.argv) > 2 else "/scratch/twlab/Juan/GOSSAMER_Data/all_donors"
OUT = f"{D}/analysis"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
#: must MATCH the packet's bin size — 1 kb for short-read arms (default), 100 kb for the
#: HiFi long-read arms. At 100 kb every element is far sub-bin, so a per-element value is
#: really its 100 kb neighbourhood's; see the LR write-up's caveat before ranking on it.
BIN = int(sys.argv[3]) if len(sys.argv) > 3 else 1000

asm = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

ann = pl.read_parquet(f"{D}/{asm}.annotations.parquet")
mot = pl.read_parquet(f"{D}/{asm}.motifs.parquet")

# ---- genes ----
g = F.load_features(GTF, feature="exon", group_by="gene_name")
t = F.annotate_features(g, ann, bin_size=BIN, coordinate="reference")
t = F.add_motif_composition(t, g, mot, bin_size=BIN, coordinate="reference")
t = t.with_columns(pl.lit(asm).alias("assembly"))
t.write_parquet(f"{OUT}/{asm}.genes.distortion.parquet")
t.write_csv(f"{OUT}/{asm}.genes.distortion.tsv", separator="\t")
print(f"[{asm}] genes: {t.height:,} x {t.width}", flush=True)

# ---- cCREs, all three SCREEN classes in one table ----
parts = []
for cls in ("PLS", "pELS", "dELS"):
    f = F.read_bed(f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz")
    x = F.annotate_features(f, ann, bin_size=BIN, coordinate="reference")
    x = F.add_motif_composition(x, f, mot, bin_size=BIN, coordinate="reference")
    parts.append(x.with_columns(pl.lit(cls).alias("ccre_class")))
    print(f"[{asm}] cCRE {cls}: {x.height:,}", flush=True)
c = pl.concat(parts, how="diagonal").with_columns(pl.lit(asm).alias("assembly"))
c.write_parquet(f"{OUT}/{asm}.ccre.distortion.parquet")
print(f"[{asm}] cCRE total: {c.height:,} x {c.width} -> parquet only (TSV would be ~350 MB)",
      flush=True)
