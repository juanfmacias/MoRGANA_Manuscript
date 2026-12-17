"""Block-permutation p-values for Figure 6 B-G: is a feature class's D_ST distribution special at its recurrence?

FATA's request relayed by Juan, 2026-09-20: "ask gossamer for the block permutation". The figure draws, per class,
a 10 x 4 grid of log2(obs/exp) over recurrence x Wright D_ST band, where exp is the conditional-independence
expectation WITHIN each recurrence column. It has no statistic. This adds one.

THE NULL: a class's membership is independent of the recurrence x D_ST field, GIVEN the class's own spatial
structure. The randomisation is a circular rotation of the class indicator along the ordered autosomal 1 kb grid,
independently per chromosome, a fresh offset per chromosome per permutation.

WHY ROTATION AND NOT A FIXED BLOCK. FATA measured the pseudo-replication rather than assuming it (job 47990574):
collapsing each cell's bins at a 100 kb gap gives a MEDIAN inflation of 1.4x, max 8.2x, and it is class-dependent
(PLS 1.1, intron 1.6). Her earlier estimate, and the one I would have reached from the pCLAI window, was ~100x. A
fixed 100 kb block would impose a single scale on twelve classes with different structure; a rotation preserves
whatever autocorrelation each class actually has and has no scale to choose.

WHY THE SELF-INCLUSION BIAS DOES NOT NEED FIXING. `bg` includes the class's own bins, so `exp` is partly a
function of `obs` and lfc is shrunk toward zero -- worst for the large classes (intron 38.8 % of background,
tandem repeat 41.6 %). A permutation test does not need an unbiased estimator, only the SAME estimator on observed
and permuted data: the bias is present in both and cancels. So lfc is computed exactly as the figure computes it,
self-inclusion included, on every permutation.

WHAT ROTATION PRESERVES EXACTLY: the class's run-length structure and autocorrelation, the recurrence x D_ST field,
the class's genome-wide size, and its per-chromosome composition (rotation is within chromosome, so a class that
merely prefers certain chromosomes gains no signal from that). It breaks only the alignment between class and
field, which is the null.

EMITS <out>/fig6_perm.<figure>.tsv  the field table with yb as the band name + yb_rank 1-4, n_perm,
                                    p_emp, q_bh_within_figure, q_bh_combined,
                                    lfc_null_mean, lfc_null_sd, and the observed columns carried through
      <out>/fig6_perm.field_check.tsv  my recomputed field beside FATA's, cell by cell, before any permutation
      <out>/fig6_perm.rows.tsv        one row per band x class: the two POOLED row statistics, shift and trend,
                                      each with its own empirical p and BH q within figure

Usage: fig6_block_permutation.py <packet_dir> <out_dir> [--perms 10000] [--seed 20260920]
"""
import os
import resource
import sys
import time

import numpy as np
import polars as pl

D = sys.argv[1].rstrip("/")
OUT = sys.argv[2].rstrip("/")
B = int(sys.argv[sys.argv.index("--perms") + 1]) if "--perms" in sys.argv else 10000
SEED = int(sys.argv[sys.argv.index("--seed") + 1]) if "--seed" in sys.argv else 20260920
ANA = f"{D}/analysis"
FATA = "/scratch/twlab/Juan/FATA_Data/cohorts"
REFANN = "/scratch/twlab/Juan/GOSSAMER_Data/refs/GRCh38_bin_annotations.1kb.parquet"
KEY = ["contig", "start"]
AUTO = [f"chr{i}" for i in range(1, 23)]
os.makedirs(OUT, exist_ok=True)
# FATA's exact label strings, newline included, so the output joins straight onto her field table.
WRIGHT = [(0.05, "little\n<0.05"), (0.15, "moderate\n0.05-0.15"), (0.25, "great\n0.15-0.25")]
TOP = "very great\n>0.25"

# ---------------------------------------------------------------- the field, rebuilt
t0 = time.time()
# The D_ST the figure is drawn on is the IS_DISTORTED one, not leakage. Checked, not assumed: is_distorted has
# 179,477 autosomal bins with a defined dst_value, which is exactly the field size FATA states, while
# ref_align_source_leakage has 430,185 and would have been a different figure. For an indicator metric
# dst_value == dst_presence (both 179,477 here), which is why either column name reaches the same field.
dv = (pl.read_parquet(f"{ANA}/cohort.dst_is_distorted.parquet", columns=KEY + ["dst_value"])
        .filter(pl.col("contig").is_in(AUTO)))
rec = (pl.read_parquet(f"{D}/cohort_recurrence.parquet", columns=KEY + ["n_assemblies", "n_simple"])
         .filter(pl.col("contig").is_in(AUTO))
         .with_columns((pl.col("n_assemblies") - pl.col("n_simple")).alias("n_nonsimple"))
         .select(KEY + ["n_nonsimple", "n_assemblies"]))
f = dv.join(rec, on=KEY, how="inner").filter(pl.col("dst_value").is_not_null())
yb = pl.when(pl.col("dst_value") < WRIGHT[0][0]).then(pl.lit(WRIGHT[0][1]))
for hi, lab in WRIGHT[1:]:
    yb = yb.when(pl.col("dst_value") < hi).then(pl.lit(lab))
f = f.with_columns(yb.otherwise(pl.lit(TOP)).alias("yb"),
                   # LEFT-CLOSED deciles, [0.0,0.1) .. [0.9,1.0], computed in INTEGER arithmetic. Two reasons,
                   # both found by reproducing FATA's table: a ceil() puts breadth exactly 0.5 in column 5 where
                   # she has it in 6, and with 464 haplotypes 0.5 (=232/464) is one of only two exactly
                   # representable tenths, so 67 bins pile up on that edge; and breadth*10 in floating point
                   # lands on 3.9999999 for values that are exactly 0.4, moving another bin or two per column.
                   ((pl.col("n_nonsimple") * 10) // pl.col("n_assemblies") + 1).clip(1, 10)
                     .cast(pl.Int32).alias("xb"))
print(f"field: {f.height:,} autosomal bins with a defined dst_value  [{time.time()-t0:.0f}s]", flush=True)

ann = pl.read_parquet(REFANN, columns=["chrom", "bin_start", "in_PLS", "in_pELS", "in_dELS", "in_exon_coding_tx",
                                       "in_exon_noncoding_tx", "gene_part", "RM_class", "in_GIAB_segdups",
                                       "in_GIAB_AllTandemRepeats"]).rename({"chrom": "contig", "bin_start": "start"})
f = f.join(ann, on=KEY, how="left")
f = f.with_columns(
    pl.col("in_PLS").fill_null(False).alias("PLS"), pl.col("in_pELS").fill_null(False).alias("pELS"),
    pl.col("in_dELS").fill_null(False).alias("dELS"),
    pl.col("in_exon_coding_tx").fill_null(False).alias("coding exon"),
    pl.col("in_exon_noncoding_tx").fill_null(False).alias("non-coding exon"),
    (pl.col("gene_part") == "intron").fill_null(False).alias("intron"),
    (pl.col("RM_class") == "LINE").fill_null(False).alias("LINE"),
    (pl.col("RM_class") == "SINE").fill_null(False).alias("SINE"),
    (pl.col("RM_class") == "LTR").fill_null(False).alias("LTR/ERV"),
    (pl.col("RM_class") == "Satellite").fill_null(False).alias("Satellite"),
    pl.col("in_GIAB_segdups").fill_null(False).alias("segmental duplication"),
    pl.col("in_GIAB_AllTandemRepeats").fill_null(False).alias("tandem repeat"))
MAIN = ["PLS", "pELS", "dELS", "coding exon", "non-coding exon", "intron"]
SUPP = ["LINE", "SINE", "LTR/ERV", "segmental duplication", "tandem repeat", "Satellite"]

f = f.sort(["contig", "start"])
YB = [WRIGHT[0][1], WRIGHT[1][1], WRIGHT[2][1], TOP]
BAND_RANK = {lab.split("\n")[0]: i + 1 for i, lab in enumerate(YB)}
ybi = {lab: i for i, lab in enumerate(YB)}
cell = (f["xb"].to_numpy() - 1) * 4 + np.array([ybi[y] for y in f["yb"].to_list()], dtype=np.int64)
colx = f["xb"].to_numpy() - 1
NC, NX = 40, 10
bg = np.bincount(cell, minlength=NC).astype(np.float64)
bgx = np.bincount(colx, minlength=NX).astype(np.float64)
chrom_codes = f["contig"].to_numpy()
starts = np.flatnonzero(np.r_[True, chrom_codes[1:] != chrom_codes[:-1]])
segs = list(zip(starts, np.r_[starts[1:], len(chrom_codes)]))
print(f"grid: {NC} cells, {len(segs)} chromosome segments; bg total {int(bg.sum()):,}", flush=True)


def lfc_of(mask):
    obs = np.bincount(cell[mask], minlength=NC).astype(np.float64)
    obsx = np.bincount(colx[mask], minlength=NX).astype(np.float64)
    exp = np.repeat(obsx, 4) * np.divide(bg, np.repeat(bgx, 4), out=np.zeros(NC), where=np.repeat(bgx, 4) > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((obs > 0) & (exp > 0), np.log2(np.divide(obs, exp, out=np.ones(NC), where=exp > 0)), np.nan), obs, exp


# A ROW is one Wright band across all ten recurrence deciles -- cells band, band+4, ... band+36. The cell-wise
# test asks "is this square extreme"; the figure claims "this band is displaced", which is a row statement, and
# a whole row of the same sign is evidence the cell-wise test throws away.
ROW = [np.arange(NX) * 4 + b for b in range(4)]
LO, HI = slice(0, 5), slice(5, 10)


def row_stats(obs, exp):
    """Two POOLED statistics per row, per Juan's sum_num/sum_den rule -- which also makes them always finite
    where a mean of per-cell lfc would not be. A cell with obs == 0 has an undefined lfc and would drop out of
    a mean, and it would drop out on some rotations and not others, so the null and the observation would be
    computed over different cell sets. Pooling has no such hole: the row's counts simply add.

      shift = log2(sum obs / sum exp) over the ten deciles -- is the band displaced overall
      trend = the same pooled ratio in deciles 6-10 MINUS deciles 1-5 -- does the displacement grow with
              recurrence, which is the actual claim of the figure

    The 6-10 vs 1-5 split is the median of the decile axis, not a tuned cut. A band can score null on shift and
    strongly on trend (dELS 'great' runs negative at low recurrence and positive at high, summing to nearly
    nothing), so the two are complementary and both are reported.
    """
    sh = np.full(4, np.nan)
    tr = np.full(4, np.nan)
    for b, idx in enumerate(ROW):
        o, e = obs[idx], exp[idx]
        so, se = o.sum(), e.sum()
        if so > 0 and se > 0:
            sh[b] = np.log2(so / se)
        olo, elo, ohi, ehi = o[LO].sum(), e[LO].sum(), o[HI].sum(), e[HI].sum()
        if olo > 0 and elo > 0 and ohi > 0 and ehi > 0:
            tr[b] = np.log2(ohi / ehi) - np.log2(olo / elo)
    return sh, tr


# ---------------------------------------------------------------- reproduce FATA's field before testing
fat = pl.read_csv(f"{FATA}/fig6bg_field.tsv", separator="\t")
# her labels are used verbatim now, so no normalisation -- if the join ever misses, that is a real disagreement
rows = []
for cls in MAIN + SUPP:
    m = f[cls].to_numpy()
    lfc, obs, exp = lfc_of(m)
    for i in range(NC):
        rows.append(dict(cls=cls, xb=i // 4 + 1, yb=YB[i % 4], bg=int(bg[i]), obs=int(obs[i]),
                         bgx=int(bgx[i // 4]), obsx=int(np.bincount(colx[m], minlength=NX)[i // 4]),
                         exp=float(exp[i]), lfc=float(lfc[i]) if np.isfinite(lfc[i]) else None))
mine = pl.DataFrame(rows)
chk = (mine.filter(pl.col("cls").is_in(MAIN))
           .join(fat.rename({"class": "cls", "bg": "bg_fata", "obs": "obs_fata", "bgx": "bgx_fata",
                             "obsx": "obsx_fata", "lfc": "lfc_fata"}).drop("exp"),
                 on=["cls", "xb", "yb"], how="full", coalesce=True))


def tidy(df):
    """FATA's yb strings carry a newline so the figure axis wraps; a data file must not. Write the band NAME and
    its rank instead -- a quoted embedded newline makes the TSV unreadable to awk/cut and invites a silent
    mis-parse. The join against her table already happened above, in memory, on her exact strings."""
    return (df.with_columns(pl.col("yb").str.extract(r"^([^\n]+)").alias("yb"))
              .with_columns(pl.col("yb").replace_strict(BAND_RANK, return_dtype=pl.Int32).alias("yb_rank")))


tidy(chk).write_csv(f"{OUT}/fig6_perm.field_check.tsv", separator="\t")
for c in ("bg", "obs", "bgx", "obsx"):
    d = chk.filter(pl.col(c) != pl.col(f"{c}_fata")).height if f"{c}_fata" in chk.columns else -1
    print(f"  field check {c}: {d} cells differ from FATA's table", flush=True)

# ---------------------------------------------------------------- permute
rng = np.random.default_rng(SEED)
res = []
rows_res = []
for cls in MAIN + SUPP:
    t1 = time.time()
    m = f[cls].to_numpy()
    obs_lfc, obs_n, exp_n = lfc_of(m)
    ge = np.zeros(NC, dtype=np.int64)
    acc = np.zeros(NC); acc2 = np.zeros(NC); nfin = np.zeros(NC)
    obs_sh, obs_tr = row_stats(obs_n, exp_n)
    ge_sh = np.zeros(4, dtype=np.int64); ge_tr = np.zeros(4, dtype=np.int64)
    nf_sh = np.zeros(4); nf_tr = np.zeros(4)
    a_sh = np.zeros(4); a_sh2 = np.zeros(4); a_tr = np.zeros(4); a_tr2 = np.zeros(4)
    rolled = np.empty_like(m)
    for _ in range(B):
        for s, e in segs:
            k = int(rng.integers(0, e - s))
            seg = m[s:e]
            rolled[s:e] = np.concatenate((seg[-k:], seg[:-k])) if k else seg
        pl_lfc, pl_obs, pl_exp = lfc_of(rolled)
        p_sh, p_tr = row_stats(pl_obs, pl_exp)
        for st, obs_st, gx, nfx, ax, ax2 in ((p_sh, obs_sh, ge_sh, nf_sh, a_sh, a_sh2),
                                             (p_tr, obs_tr, ge_tr, nf_tr, a_tr, a_tr2)):
            fb = np.isfinite(st)
            nfx += fb
            ax[fb] += st[fb]; ax2[fb] += st[fb] ** 2
            gx += (np.abs(np.where(fb, st, 0.0)) >= np.abs(np.nan_to_num(obs_st, nan=np.inf))) & fb
        fin = np.isfinite(pl_lfc)
        nfin += fin
        acc[fin] += pl_lfc[fin]; acc2[fin] += pl_lfc[fin] ** 2
        ge += (np.abs(np.where(fin, pl_lfc, 0.0)) >= np.abs(np.nan_to_num(obs_lfc, nan=np.inf))) & fin
    mean = np.divide(acc, nfin, out=np.full(NC, np.nan), where=nfin > 0)
    sd = np.sqrt(np.clip(np.divide(acc2, nfin, out=np.full(NC, np.nan), where=nfin > 0) - mean ** 2, 0, None))
    p = (1 + ge) / (B + 1)
    for i in range(NC):
        res.append(dict(figure="main" if cls in MAIN else "supplement", cls=cls, xb=i // 4 + 1, yb=YB[i % 4],
                        bg=int(bg[i]), obs=int(obs_n[i]), exp=float(exp_n[i]),
                        lfc=float(obs_lfc[i]) if np.isfinite(obs_lfc[i]) else None,
                        n_perm=B, n_perm_finite=int(nfin[i]), lfc_null_mean=float(mean[i]),
                        lfc_null_sd=float(sd[i]), p_emp=float(p[i]) if np.isfinite(obs_lfc[i]) else None))
    for b in range(4):
        idx = ROW[b]
        drawn = np.isfinite(obs_lfc[idx])
        rec = dict(figure="main" if cls in MAIN else "supplement", cls=cls, yb=YB[b], n_drawn=int(drawn.sum()),
                   n_pos=int((obs_lfc[idx][drawn] > 0).sum()), n_neg=int((obs_lfc[idx][drawn] < 0).sum()),
                   obs_total=int(obs_n[idx].sum()), exp_total=float(exp_n[idx].sum()), n_perm=B)
        for nm, val, gx, nfx, ax, ax2 in (("shift", obs_sh[b], ge_sh[b], nf_sh[b], a_sh[b], a_sh2[b]),
                                          ("trend", obs_tr[b], ge_tr[b], nf_tr[b], a_tr[b], a_tr2[b])):
            mu = ax / nfx if nfx > 0 else np.nan
            rec[nm] = float(val) if np.isfinite(val) else None
            rec[f"{nm}_null_mean"] = float(mu) if nfx > 0 else None
            rec[f"{nm}_null_sd"] = float(np.sqrt(max(ax2 / nfx - mu ** 2, 0.0))) if nfx > 0 else None
            rec[f"p_{nm}"] = float((1 + gx) / (B + 1)) if np.isfinite(val) else None
            rec[f"n_perm_finite_{nm}"] = int(nfx)
        rows_res.append(rec)
    print(f"  {cls}: {B:,} rotations in {time.time()-t1:.0f}s; "
          f"cells p<0.05 {int((p[np.isfinite(obs_lfc)] < 0.05).sum())} of {int(np.isfinite(obs_lfc).sum())}", flush=True)

out = pl.DataFrame(res)


def bh(df, col):
    d = df.filter(pl.col("p_emp").is_not_null()).sort("p_emp")
    n = d.height
    q = np.minimum.accumulate((d["p_emp"].to_numpy() * n / np.arange(1, n + 1))[::-1])[::-1]
    return d.with_columns(pl.Series(col, np.clip(q, 0, 1)))


parts = [bh(out.filter(pl.col("figure") == fig), "q_bh_within_figure") for fig in ("main", "supplement")]
out = (out.join(pl.concat(parts).select("figure", "cls", "xb", "yb", "q_bh_within_figure"),
                on=["figure", "cls", "xb", "yb"], how="left")
          .join(bh(out, "q_bh_combined").select("figure", "cls", "xb", "yb", "q_bh_combined"),
                on=["figure", "cls", "xb", "yb"], how="left"))
for fig in ("main", "supplement"):
    sub = out.filter(pl.col("figure") == fig)
    tidy(sub).write_csv(f"{OUT}/fig6_perm.{fig}.tsv", separator="\t")
    sig = sub.filter(pl.col("q_bh_within_figure") < 0.05)
    print(f"\n{fig}: {sub.filter(pl.col('lfc').is_not_null()).height} drawn cells, "
          f"{sig.height} with q < 0.05 within figure", flush=True)

# ---------------------------------------------------------------- row-level tables
rt = pl.DataFrame(rows_res)
for stat in ("shift", "trend"):
    parts = []
    for fig in ("main", "supplement"):
        d = rt.filter((pl.col("figure") == fig) & pl.col(f"p_{stat}").is_not_null()).sort(f"p_{stat}")
        n = d.height
        q = np.minimum.accumulate((d[f"p_{stat}"].to_numpy() * n / np.arange(1, n + 1))[::-1])[::-1]
        parts.append(d.select("figure", "cls", "yb").with_columns(
            pl.Series(f"q_{stat}", np.clip(q, 0, 1))))
    rt = rt.join(pl.concat(parts), on=["figure", "cls", "yb"], how="left")
rtt = tidy(rt)
rtt.write_csv(f"{OUT}/fig6_perm.rows.tsv", separator="\t")
for fig in ("main", "supplement"):
    sub = rtt.filter(pl.col("figure") == fig)
    print(f"\n{fig} rows: {sub.height} band x class rows; "
          f"shift q<0.05 {sub.filter(pl.col('q_shift') < 0.05).height}, "
          f"trend q<0.05 {sub.filter(pl.col('q_trend') < 0.05).height}", flush=True)
with pl.Config(tbl_rows=60, tbl_width_chars=200, float_precision=3):
    print("\n=== row statistics, every band x class (shift = pooled log2 obs/exp over the ten deciles; "
          "trend = the same pooled ratio, deciles 6-10 minus deciles 1-5) ===")
    print(rtt.sort(["figure", "cls", "yb_rank"])
             .select("figure", "cls", "yb", "n_drawn", "n_pos", "n_neg", "shift", "shift_null_sd",
                     "p_shift", "q_shift", "trend", "trend_null_sd", "p_trend", "q_trend"))

with pl.Config(tbl_rows=30, tbl_width_chars=190, float_precision=4):
    print("\n=== strongest cells by |lfc| among those with q < 0.05 (main) ===")
    print(out.filter((pl.col("figure") == "main") & (pl.col("q_bh_within_figure") < 0.05))
             .with_columns(pl.col("lfc").abs().alias("absl")).sort("absl", descending=True).head(15)
             .select("cls", "xb", "yb", "obs", "exp", "lfc", "lfc_null_mean", "lfc_null_sd", "p_emp",
                     "q_bh_within_figure"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576:.1f} GiB  "
      f"total {time.time()-t0:.0f}s")
