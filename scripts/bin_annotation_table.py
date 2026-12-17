"""Compute-ONCE per-bin annotation membership over the GRCh38 1 kb grid — all five
families, assembly-independent (GRCh38-based), joinable to any assembly's reference-track
motifs on (contig, start). Persists the overlap enrich_features discards.

Columns: gene_part (categorical, priority), in_{PLS,pELS,dELS}, in_CpG_island,
RM_class / RM_subfamily (categorical, dominant bp), in_<GIAB stratum> (15 flags: the 15 strata
listed in GIAB_STRATA that exist on disk), smaht_tier (categorical, priority
extreme>difficult>easy); appended 2026-09-11:
gene_part_bt (categorical, priority CDS > utr5 > utr3 > exon_pseudogene > exon_lncRNA >
exon_small_ncRNA > exon_other_nc > promoter_coding > promoter_lncRNA > promoter_small_ncRNA >
promoter_other_nc > promoter_pseudogene > intron > intergenic) and the overlapping flags in_CDS,
in_UTR, in_exon_coding_tx (== in_CDS | in_UTR by construction), in_exon_noncoding_tx (== the union
of the four exon_* flags), in_exon_{pseudogene,lncRNA,small_ncRNA,other_nc},
in_promoter_{coding,lncRNA,small_ncRNA,other_nc,pseudogene}. See the block comment at gene_part_bt
for the class rules and the priority semantics (promoter_* = exon-free TSS flank).

Re-running: when a table exists, the 25 original columns are recomputed and compared EXACTLY with
the table on disk (RepeatMasker dominance may differ only on exact-bp tie bins, features.py sorts
without maintain_order); the table on disk is then kept as the base and only the new columns are
appended, so existing columns never change. Any other difference, a changed bin grid or a missing
column leaves the rebuild in a hidden staging file and exits 2. Input GTF: GENCODE v37 basic (md5
e2706bb455cc69577644b4fcb56e3821, 1,843,776 lines; the driver checks the md5 before running).
"""
import os
import sys

import polars as pl

from gossamer import features as F

# The 1 kb table is the canonical compute-once one and stays the default. A bin size may be passed to build the
# SAME annotations on another grid -- Argos needs that when it browses a graph binned at that size, since the
# table keys on (chrom, bin_start) and a 1 kb file would attach to only one bin in four at 250 bp. A non-default
# build writes its own file and has nothing to compare against, so the append-only gate below simply does not fire.
BIN = int(sys.argv[sys.argv.index("--bin-size") + 1]) if "--bin-size" in sys.argv else 1000
_TAG = "1kb" if BIN == 1000 else (f"{BIN // 1000}kb" if BIN % 1000 == 0 else f"{BIN}bp")
OUT = (sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else
       f"/scratch/twlab/Juan/GOSSAMER_Data/refs/GRCh38_bin_annotations.{_TAG}.parquet")
CCRE = "/ref/twlab/data/Common_References/GRCh38_Annotations"
CGI = "/scratch/twlab/Juan/GOSSAMER_Data/refs/cpgIslandExt.hg38.sorted.bed.gz"
RMSK = "/scratch/twlab/genome/hg38/rmsk/rmsk_no_contig.txt"
GTF = "/scratch/twlab/genome/hg38/gencode.v37.basic.annotation.gtf"
FAI = "/scratch/twlab/genome/hg38/hg38.fa.fai"
GIAB = "/ref/twlab/data/Common_References/GIAB_v3.6_genome_stratifications/GRCh38@all"
SMAHT = "/scratch/twlab/Juan/GOSSAMER_Data/refs/SMaHT_difficulty"

def bedish(df, name_col=None):
    return df.with_columns(
        (pl.col(name_col) if name_col else pl.lit("x")).alias("feature_id"),
        pl.lit(".").alias("strand")).select("feature_id", "chrom", "start", "end", "strand")


def priority_categorical(part_frames, order, colname):
    """One categorical per bin by PRIORITY (first in `order` present wins), not bp-dominant --
    for nested/overlapping partitions (CDS in exon; extreme over difficult)."""
    rows = []
    for rank, name in enumerate(order):
        f = part_frames[name]
        if f.height == 0:
            continue
        rows.append(F.bin_overlaps(f, BIN).select("chrom", "bin_start")
                     .unique().with_columns(pl.lit(rank).alias("_r"),
                                            pl.lit(name).alias(colname)))
    cat = pl.concat(rows)
    return (cat.sort("_r").group_by("chrom", "bin_start", maintain_order=True)
               .agg(pl.col(colname).first()))


# --- gene_part (priority) ---
# transcript_type / transcript_id are carried only for the biotype split below; `bedish` keeps the
# five interval columns, so `gene_part` is computed from exactly the same intervals as before.
parts = F.gene_subfeatures(GTF, group_by="gene_name", chrom_sizes=FAI,
                           keep_attrs=("gene_id", "gene_type", "transcript_type", "transcript_id"))
GP_ORDER = ["CDS", "utr5", "utr3", "promoter", "exon", "intron", "intergenic"]
gene_part = priority_categorical({k: bedish(parts[k]) for k in GP_ORDER}, GP_ORDER, "gene_part")
print(f"gene_part: {gene_part.height:,} bins", flush=True)

# --- gene_part_bt: the same parts with exons and promoters split by transcript biotype (Juan,
# 2026-09-11: "did we separate coding exons from non-coding exons?").
# A transcript is CODING when it has >= 1 CDS row in this GTF (data, not name). GENCODE v37 basic,
# measured 2026-09-11: every transcript_type is 100% or 0% CDS-bearing, and exon bp == CDS + UTR bp
# exactly for all 60,766 coding transcripts (this GTF's UTR rows include the stop codon), so CDS u UTR
# IS the coding-transcript exon footprint. Non-coding transcripts: pseudogene when transcript_type OR
# gene_type contains "pseudogene" (the basic set's processed_transcript / retained_intron models sit
# almost entirely in transcribed_*/unitary pseudogene genes), lncRNA by transcript or gene type, small
# ncRNA by the fixed list below, other_nc for the rest (in v37 basic that is exactly TEC, 1,054 tx).
# Promoters (TSS -2000/+200 of every transcript row) are split the same way, because a processed
# pseudogene or a miRNA hairpin has no promoter of its own: its window is 2.2 kb of flank, and for
# pseudogenes that flank is the paralogous terrain this split is meant to isolate.
# PRIORITY SEMANTICS (deliberate, differs from gene_part): every exon class outranks every promoter
# class, so a promoter_* bin is an EXON-FREE flank; the TSS bin itself is utr5 (coding) or exon_*
# (non-coding), and a lncRNA exon inside a coding promoter window (bidirectional promoter) is
# exon_lncRNA, not promoter_coding. Among promoters, coding > lncRNA > small_ncRNA > other_nc >
# pseudogene. The in_* flags are overlapping sets with no masking: use them when a bin should count
# for every class it touches (e.g. in_promoter_coding stays True on a bidirectional-promoter bin).
SMALL_NC = ["miRNA", "snRNA", "snoRNA", "misc_RNA", "rRNA", "scaRNA", "sRNA", "scRNA", "vault_RNA",
            "ribozyme", "Mt_tRNA", "Mt_rRNA"]
coding_tx = parts["CDS"].select("transcript_id").drop_nulls().unique().with_columns(pl.lit(True).alias("_coding"))
tt, gt = pl.col("transcript_type"), pl.col("gene_type")
bt_group = (pl.when(pl.col("_coding")).then(pl.lit("coding"))
              .when(tt.str.contains("pseudogene") | gt.str.contains("pseudogene")).then(pl.lit("pseudogene"))
              .when((tt == "lncRNA") | (gt == "lncRNA")).then(pl.lit("lncRNA"))
              .when(tt.is_in(SMALL_NC)).then(pl.lit("small_ncRNA"))
              .otherwise(pl.lit("other_nc")).alias("_bt"))
ex = (parts["exon"].join(coding_tx, on="transcript_id", how="left")
                   .with_columns(pl.col("_coding").fill_null(False)).with_columns(bt_group))
pr = (parts["promoter"].join(coding_tx, on="transcript_id", how="left")
                       .with_columns(pl.col("_coding").fill_null(False)).with_columns(bt_group))
assert ex["transcript_type"].null_count() == 0 and ex["transcript_id"].null_count() == 0, "exon rows without transcript attributes"
assert pr["transcript_id"].null_count() == 0, "transcript rows without transcript_id"
print("exon rows by biotype group:", ex.group_by("_bt").len().sort("_bt").to_dicts(), flush=True)
print("promoter windows by biotype group:", pr.group_by("_bt").len().sort("_bt").to_dicts(), flush=True)
GROUPS = ["pseudogene", "lncRNA", "small_ncRNA", "other_nc"]
bt_frames = {"CDS": bedish(parts["CDS"]), "utr5": bedish(parts["utr5"]), "utr3": bedish(parts["utr3"])}
bt_frames.update({f"exon_{g}": bedish(ex.filter(pl.col("_bt") == g)) for g in GROUPS})
bt_frames.update({f"promoter_{g}": bedish(pr.filter(pl.col("_bt") == g)) for g in ("coding", "lncRNA", "small_ncRNA", "other_nc", "pseudogene")})
bt_frames.update({"intron": bedish(parts["intron"]), "intergenic": bedish(parts["intergenic"])})
BT_ORDER = list(bt_frames)
gene_part_bt = priority_categorical(bt_frames, BT_ORDER, "gene_part_bt")
print(f"gene_part_bt: {gene_part_bt.height:,} bins; order {BT_ORDER}", flush=True)
bt_flags = [(n, "flag", bt_frames[n]) for n in BT_ORDER if n.startswith(("exon_", "promoter_")) or n == "CDS"]
bt_flags += [("UTR", "flag", pl.concat([bt_frames["utr5"], bt_frames["utr3"]])),
             ("exon_coding_tx", "flag", bedish(ex.filter(pl.col("_coding")))),
             ("exon_noncoding_tx", "flag", bedish(ex.filter(~pl.col("_coding"))))]

# --- smaht_tier (priority extreme>difficult>easy) ---
smaht = {}
for t in ("extreme", "difficult", "easy"):
    b = pl.read_csv(f"{SMAHT}/SMaHT_{t}_hg38.bed.gz", separator="\t", has_header=False,
                    comment_prefix="#", new_columns=["chrom", "start", "end"],
                    infer_schema_length=0).select("chrom", pl.col("start").cast(pl.Int64),
                                                   pl.col("end").cast(pl.Int64))
    smaht[t] = bedish(b)
smaht_tier = priority_categorical(smaht, ["extreme", "difficult", "easy"], "smaht_tier")
print(f"smaht_tier: {smaht_tier.height:,} bins", flush=True)

# --- flag + dominant families via bin_annotations ---
sources = []
for cls in ("PLS", "pELS", "dELS"):
    sources.append((cls, "flag", F.read_bed(f"{CCRE}/Sorted.ENCODE_CCRE_{cls}.bed.gz")))
cgi = pl.read_csv(CGI, separator="\t", has_header=False, infer_schema_length=0)
sources.append(("CpG_island", "flag", bedish(cgi.select(
    pl.col("column_1").alias("chrom"), pl.col("column_2").cast(pl.Int64).alias("start"),
    pl.col("column_3").cast(pl.Int64).alias("end")))))
rm = (pl.read_csv(RMSK, separator="\t", has_header=False, infer_schema_length=0,
                  new_columns=[f"c{i}" for i in range(1, 18)])
        .select(pl.col("c6").alias("chrom"), pl.col("c7").cast(pl.Int64).alias("start"),
                pl.col("c8").cast(pl.Int64).alias("end"),
                pl.col("c11").alias("rep_name"), pl.col("c12").alias("rep_class")))
sources.append(("RM_class", "categorical", bedish(rm, "rep_class")))
sources.append(("RM_subfamily", "categorical", bedish(rm, "rep_name")))
GIAB_STRATA = [
    ("Union", "GRCh38_alldifficultregions"), ("Union", "GRCh38_alllowmapandsegdupregions"),
    ("Mappability", "GRCh38_lowmappabilityall"), ("SegmentalDuplications", "GRCh38_segdups"),
    ("SegmentalDuplications", "GRCh38_segdups_gt10kb"),
    ("OtherDifficult", "GRCh38_allOtherDifficultregions"),
    ("OtherDifficult", "GRCh38_collapsed_duplication_FP_regions"),
    ("OtherDifficult", "GRCh38_L1H_gt500"), ("OtherDifficult", "GRCh38_MHC"),
    ("OtherDifficult", "GRCh38_KIR"), ("OtherDifficult", "GRCh38_VDJ"),
    ("LowComplexity", "GRCh38_AllTandemRepeats"),
    ("LowComplexity", "GRCh38_AllHomopolymers_ge7bp_imperfectge11bp_slop5"),
    ("GCcontent", "GRCh38_gc15_slop50"), ("GCcontent", "GRCh38_gc85_slop50"),
]
for cat, name in GIAB_STRATA:
    p = f"{GIAB}/{cat}/{name}.bed.gz"
    if not os.path.exists(p):
        continue
    df = pl.read_csv(p, separator="\t", has_header=False, comment_prefix="#",
                     new_columns=["chrom", "start", "end"], infer_schema_length=0)
    sources.append((f"GIAB_{name.replace('GRCh38_', '')}", "flag", bedish(df.select(
        "chrom", pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64)))))

fam = F.bin_annotations(sources, bin_size=BIN)
print(f"flag+dominant families: {fam.height:,} bins", flush=True)
bt = F.bin_annotations(bt_flags, bin_size=BIN)
print(f"biotype flags: {bt.height:,} bins", flush=True)

# --- join all, coalescing on (chrom,bin_start); gene_part null -> intergenic ---
# The 25 original columns are built exactly as before and come first; the biotype columns are
# appended after them so existing consumers see an unchanged prefix.
out = (smaht_tier.join(gene_part, on=["chrom", "bin_start"], how="full", coalesce=True)
                 .join(fam, on=["chrom", "bin_start"], how="full", coalesce=True)
                 .with_columns(pl.col("gene_part").fill_null("intergenic"))
                 .sort(["chrom", "bin_start"]))
flag_cols = [c for c in out.columns if c.startswith("in_") or c in ("PLS", "pELS", "dELS")]
out = out.rename({c: f"in_{c}" for c in ("PLS", "pELS", "dELS") if c in out.columns})
out = out.with_columns([pl.col(c).fill_null(False) for c in out.columns if c.startswith("in_")])
n_base = out.height
out = (out.join(gene_part_bt, on=["chrom", "bin_start"], how="left")
          .join(bt, on=["chrom", "bin_start"], how="left")
          .with_columns(pl.col("gene_part_bt").fill_null("intergenic"))
          .sort(["chrom", "bin_start"]))
out = out.with_columns([pl.col(c).fill_null(False) for c in out.columns if c.startswith("in_")])
assert out.height == n_base, (out.height, n_base)

# --- compare-before-replace. When a table already exists, the recomputed existing columns are checked
# against it EXACTLY (categoricals / Booleans, so exact equality is the criterion) and the table on
# disk is then kept as the base with only the new columns appended: every existing column stays
# byte-identical by construction, and the recomputation is the guard that the inputs (GTF, BEDs,
# rmsk, fai) have not drifted. One bounded exception: RepeatMasker dominance (features.bin_annotations,
# sort on overlap_bp without maintain_order) breaks exact-bp ties in arbitrary order, so RM_class /
# RM_subfamily may differ between runs ON TIE BINS ONLY; any difference outside a tie bin is drift.
KEY = ["chrom", "bin_start"]
STAGE = os.path.join(os.path.dirname(OUT), "." + os.path.basename(OUT) + ".new")


def refuse(msg):
    out.write_parquet(STAGE)
    print(f"{msg}\nNOT replacing {OUT}; rebuild left at {STAGE}", flush=True)
    raise SystemExit(2)


def rm_tie_bins(frame):
    """Bins where the two most-covering RepeatMasker labels have EQUAL bp: the only bins where
    features.bin_annotations' unordered sort can legitimately give a different dominant label."""
    top = (F.bin_overlaps(frame, BIN).sort("overlap_bp", descending=True)
             .group_by("chrom", "bin_start", maintain_order=True).agg(pl.col("overlap_bp").head(2).alias("t")))
    # first()/last() rather than get(1): polars 1.8.2 raises "get index is out of bounds" on the
    # single-label bins even when a list.len() == 2 predicate stands beside it (job 47023157).
    return (top.filter(pl.col("t").list.len() == 2)
               .filter(pl.col("t").list.first() == pl.col("t").list.last())
               .select(KEY))


if os.path.exists(OUT):
    old = pl.read_parquet(OUT).sort(KEY)
    missing = [c for c in old.columns if c not in out.columns]
    if missing:
        refuse(f"existing columns absent from the rebuild: {missing}")
    new = out.select(old.columns).sort(KEY)
    if old.height != new.height or not old.select(KEY).equals(new.select(KEY)):
        refuse(f"bin grid changed: {old.height:,} rows on disk vs {new.height:,} rebuilt")
    masks = {c: ((old[c] != new[c]) | (old[c].is_null() != new[c].is_null())).fill_null(False) for c in old.columns}
    diffs = {c: int(m.sum()) for c, m in masks.items()}
    RM = {"RM_class": bedish(rm, "rep_class"), "RM_subfamily": bedish(rm, "rep_name")}
    bad = {c: n for c, n in diffs.items() if n and c not in RM}
    print(f"  deterministic columns ({len(old.columns) - len(RM)}) reproduced exactly: {not bad}; "
          f"raw differences: " + ", ".join(f"{c}={n:,}" for c, n in diffs.items() if n), flush=True)
    for c, frame in RM.items():  # differences allowed ONLY on exact-bp tie bins, and nowhere else
        if diffs[c]:
            outside = old.filter(masks[c]).select(KEY).join(rm_tie_bins(frame), on=KEY, how="anti").height
            print(f"  {c}: {diffs[c]:,} bins differ, {outside:,} of them outside exact-bp tie bins", flush=True)
            if outside:
                bad[c] = outside
    print(f"compare-before-replace: {old.height:,} bins; {len(old.columns)} existing columns reproduced "
          f"(RepeatMasker differences confined to tie bins): {not bad}", flush=True)
    if bad:
        refuse("\n".join(f"  column {c}: {n:,} bins differ" for c, n in bad.items()))
    new_cols = [c for c in out.columns if c not in old.columns]
    final = (old.join(out.select(KEY + new_cols), on=KEY, how="left")
                .with_columns(pl.col("gene_part_bt").fill_null("intergenic"),
                              *[pl.col(c).fill_null(False) for c in new_cols if c.startswith("in_")]))
    assert final.height == old.height, (final.height, old.height)
    print(f"appended {len(new_cols)} columns to the existing {len(old.columns)}: {new_cols}", flush=True)
else:
    final = out

# --- self-checks on the NEW columns (identities that hold by construction; a failure means the
# biotype split did not engage the way the docstring says) ---
gp_cds, bt_cds = final["gene_part"] == "CDS", final["gene_part_bt"] == "CDS"
assert (gp_cds == bt_cds).all() and (gp_cds == final["in_CDS"]).all(), "CDS identity gene_part == gene_part_bt == in_CDS broken"
assert (final["in_exon_coding_tx"] == (final["in_CDS"] | final["in_UTR"])).all(), "coding-transcript exon footprint != CDS u UTR"
newflags = [c for c in final.columns if c.startswith("in_") and (c[3:] in ("CDS", "UTR") or c[3:].startswith(("exon_", "promoter_")))]
empty = [c for c in newflags if final[c].sum() == 0] + [g for g in BT_ORDER if (final["gene_part_bt"] == g).sum() == 0]
assert not empty, f"biotype classes with no bins: {empty}"
summary_bt = final.group_by("gene_part_bt").len().sort("len", descending=True)
summary_fl = final.select([pl.col(c).sum().alias(c[3:]) for c in newflags]).transpose(include_header=True, header_name="flag", column_names=["n_bins"])

final.write_parquet(STAGE)
os.replace(STAGE, OUT)
print(f"wrote {final.height:,} bins x {len(final.columns)} cols -> {OUT}", flush=True)
print("columns:", final.columns, flush=True)
with pl.Config(tbl_rows=30):
    print(summary_bt, flush=True)
    print(summary_fl, flush=True)
