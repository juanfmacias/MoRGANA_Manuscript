"""How big is the pre/post strand-fix batch effect, relative to the spread D_ST measures?

Juan, 2026-08-29: "how large is the effect of the strand fix issue? if it's very small,
it's really not important."

The concern: batch01/02 graphs predate MoRGANA's short-read strand fix (8fe51e7),
batch03/04 postdate it. D_ST is a variance ratio across haplotypes. If ancestry clusters
are unevenly spread across batches, a systematic pre/post offset lands in the numerator and
inflates D_ST.

What matters is NOT the offset in isolation but the offset RELATIVE to the
haplotype-to-haplotype spread it competes with. MoRGANA measured 0.28 points of
manufactured displacement on short read; this measures what actually survives into the
three metrics D_ST will run on.

REFERENCE TRACK only -- D_ST is per reference interval.
"""
import glob, os, polars as pl

D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
MAN = f"{D}/Parameters/hprc_r2_manifest.tsv"
batch = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2] for l in open(MAN) if l.strip()}

rows = []
for p in sorted(glob.glob(f"{D}/*.annotations.parquet")):
    asm = os.path.basename(p).replace(".annotations.parquet", "")
    ann = pl.read_parquet(p, columns=["metric_name", "status", "coordinate_system",
                                      "numerator", "denominator"])
    r = {"assembly": asm, "batch": batch.get(asm, "?"),
         "arm": "pre" if batch.get(asm) in ("batch01", "batch02") else "post"}
    for lab, mt in (("coverage", "ref_align_coverage_imbalance"),
                    ("contamination", "ref_align_sink_contamination")):
        d = ann.filter((pl.col("metric_name") == mt) & (pl.col("status") == "ok"))
        n, den = d["numerator"].sum(), d["denominator"].sum()
        r[lab] = (n / den) if den else float("nan")
    m = pl.read_parquet(f"{D}/{asm}.motifs.parquet",
                        columns=["coordinate_system", "motif", "motif_family"])
    ref = m.filter(pl.col("coordinate_system") == "reference")
    r["distorted"] = 100.0 * ref.filter(pl.col("motif") != "simple").height / ref.height
    r["strong"] = 100.0 * ref.filter(
        pl.col("motif_family").is_in(["strong", "structural_relocation"])).height / ref.height
    rows.append(r)

df = pl.DataFrame(rows)
df.write_csv(f"{D}/batch_effect.tsv", separator="\t")

print(f"{'metric':<16} {'pre mean':>11} {'post mean':>11} {'offset':>10} "
      f"{'within-arm SD':>14} {'offset/SD':>10}")
print("-" * 78)
for k in ("coverage", "contamination", "distorted", "strong"):
    pre = df.filter(pl.col("arm") == "pre")[k]
    post = df.filter(pl.col("arm") == "post")[k]
    sd = (pre.std() + post.std()) / 2
    off = post.mean() - pre.mean()
    print(f"{k:<16} {pre.mean():>11.4f} {post.mean():>11.4f} {off:>+10.4f} "
          f"{sd:>14.4f} {abs(off)/sd if sd else float('nan'):>10.2f}")

print(f"\n  n pre {df.filter(pl.col('arm')=='pre').height}   "
      f"n post {df.filter(pl.col('arm')=='post').height}")
print("\n=== per batch ===")
print(df.group_by("batch").agg(
    pl.len().alias("n"),
    pl.col("coverage").mean().round(4), pl.col("contamination").mean().round(4),
    pl.col("distorted").mean().round(3), pl.col("strong").mean().round(3)).sort("batch"))
print("\nREAD: offset/SD is the batch effect in units of the haplotype spread D_ST works on.")
print("Well under 1 means the batch offset is small next to the variation being partitioned.")
