"""Intersect the HG002 GIAB truth-set VCF with HG002's transport-graph distortion.

Non-circular: the variants are GIAB truth (what HG002 really is), the distortion is measured
from the transport graph (how HG002's simulated reads scatter on GRCh38). So "which truth
variants sit in distorted regions" = which real variants a GRCh38-based caller would find
hard, independent of any caller.

Diploid distortion is primary (a real caller works from pooled mat+pat reads); mat_/pat_
carry the per-haplotype attribution, and the truth VCF's phased GT says which haplotype
actually carries each variant.

Coordinates: the GRCh38 truth VCF matches the graph's GRCh38 reference track (verified).
"""
import json
import os
import sys

import polars as pl

from gossamer import io as gio, schema as S
from gossamer.stitch import stitch
from gossamer.spiders import classify_motifs
from gossamer import variants as V

BIN = 1000
ROOT = "/scratch/twlab/Juan/HPRC_r2/MoRGANA/HG002/transport_graph"
MOT = "/scratch/twlab/Juan/GOSSAMER_Data/hg002"
GIAB = "/ref/twlab/data/Common_References/HG002_NA24385_son_v5.0q"
# argv: <tag> (smvar|stvar). Reuses the diploid motifs once built.
TAG = sys.argv[1] if len(sys.argv) > 1 else "smvar"
VCF = f"{GIAB}/HG002_GRCh38_v5.0q_{TAG}.vcf.gz"
OUT = "/scratch/twlab/Juan/GOSSAMER_Data/hg002/variants"
os.makedirs(OUT, exist_ok=True)

# --- 1. diploid stitch (mat+pat on the shared GRCh38 reference layer) -> diploid motifs ---
dip_path = f"{MOT}/HG002_diploid.motifs.parquet"
if os.path.exists(dip_path):
    diploid = pl.read_parquet(dip_path)
    print(f"[HG002] diploid motifs already present: {dip_path}", flush=True)
else:
    frames = [gio.scan_graph(ROOT, assembly=a, edge_type=et).collect()
              for a in ("HG002_mat", "HG002_pat") for et in S.EDGE_TYPES]
    print(f"[HG002] stitching {sum(f.height for f in frames):,} edges -> diploid", flush=True)
    res = stitch(frames, dedupe_edges=True)
    print(f"[HG002] stitch report: {json.dumps(res.report)}", flush=True)
    diploid = classify_motifs(res.graph, bin_size=BIN)
    diploid.write_parquet(dip_path)
    print(f"[HG002] wrote {diploid.height:,} diploid motif calls -> {dip_path}", flush=True)

ref = diploid.filter(pl.col("coordinate_system") == "reference")
dup = ref.group_by("contig", "start").len().filter(pl.col("len") > 1).height
print(f"[HG002] diploid reference rows: {ref.height:,}; bins>1row: {dup} (must be 0)", flush=True)
assert dup == 0

# --- 2. annotate the truth VCF ---
mat = pl.read_parquet(f"{MOT}/HG002_mat.motifs.parquet")
pat = pl.read_parquet(f"{MOT}/HG002_pat.motifs.parquet")
vdf = V.read_vcf(VCF)
print(f"[HG002] truth variants: {vdf.height:,}", flush=True)

ann = V.annotate_variants(vdf, {"": diploid, "mat": mat, "pat": pat}, bin_size=BIN)
# zygosity from the phased truth GT
ann = ann.with_columns(
    pl.when(pl.col("GT").str.replace_all(r"\|", "/").is_in(["1/1"])).then(pl.lit("hom_alt"))
      .when(pl.col("GT").str.contains("0")).then(pl.lit("het"))
      .otherwise(pl.lit("other")).alias("zygosity"),
    pl.col("GT").str.contains(r"\|").alias("phased"))

out = f"{OUT}/HG002.{TAG}.distortion.parquet"
ann.write_parquet(out)
print(f"[HG002 {TAG}] wrote {ann.height:,} annotated variants -> {out}", flush=True)

# --- 3. the intersection summary ---
a = ann.filter(pl.col("motif").is_not_null())
n = a.height
dist = a.filter(pl.col("motif") != "simple").height
print(f"\n[HG002] {n:,} variants on an annotated diploid bin; "
      f"{dist:,} ({dist/n*100:.2f}%) on a DISTORTED bin")
print("[HG002] distorted-bin rate by zygosity:")
for r in (a.group_by("zygosity").agg((pl.col("motif") != "simple").mean().alias("frac"),
                                     pl.len().alias("n")).sort("zygosity").iter_rows(named=True)):
    print(f"    {r['zygosity']:9s} {r['frac']*100:5.2f}%  (n={r['n']:,})")
print("[HG002] variant count by diploid motif class:")
for r in (a.group_by("motif").len().sort("len", descending=True).iter_rows(named=True)):
    print(f"    {r['motif']:14s} {r['len']:,}")
