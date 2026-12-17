"""Are the variants themselves at positions from which reads flow to the paralog, or merely in a leaking bin?

Juan, 2026-09-12: "determine if the variants themselves are in the positions between which reads would flow to the
paralog. Or are they just in the same bin?"  The transport graph answers at 1 kb; this answers at the base, from the
sequence side of the same region analysis (MoRGANA keeps no BAMs):

  1. PIECE MEMBERSHIP  the paralog copy (B) aligned to the locus (A) falls into pieces (region_psv_ref.sbatch keeps
     the PAF). A fragment can only be pulled to B if its whole span has a B counterpart, so a variant outside every
     piece is not at a position reads flow from, whatever its bin does.
  2. THE FRAGMENT'S DECISION  the lattice is PAIRED (read length 150; fragment lengths 255, 328, 384, 457; a start
     every 5 bp once the 8 phases of stride 40 are combined) and minibwa places the pair, so the unit of decision is
     the fragment: both mates' bases count, the unsequenced middle does not. A lattice read is an error-free tile of
     the haplotype: against GRCh38 it mismatches A at the sites where the haplotype carries B's allele and mismatches
     B where it carries A's; private variants and third alleles mismatch both alike. So the PSVs inside the two
     mates decide: weight 1 per SNV PSV, (6 + length)/4 mismatch-equivalents per indel PSV (bwa's gap open 6 +
     1/bp over a mismatch's 4, capped at 40 -- the 312 bp Alu SORD2P carries at 45,072,613 is decisive either way);
     net score = sum over sites of +w (haplotype matches B) or -w (matches A); > 0 -> the fragment prefers B (leaves,
     MAPQ mid), = 0 -> a tie (MAPQ0, split_rule all-xa halves it), < 0 -> it stays; a fragment not entirely inside
     one piece has no full B counterpart and stays. Haplotype states come from region_psv_alleles.py rolled up in
     <tag>.psv_alleles.tsv (SNV PSVs) and <tag>.psv_indels.tsv (indel PSVs). --unit read scores single 150 bp reads
     instead (the naive model), for comparison.
  3. CALIBRATION  the same model over every fragment of the region gives a predicted leak per 1 kb bin per cluster
     (mates assigned to the bin of their midpoint), set beside the observed leak of along_region.tsv. The model is
     only trusted at the variants if it reproduces the bin profile.

EMITS <region>/<tag>.variant_pieces.tsv        every record of the gene: piece, identity, distance to edges, PSVs within reach
      <region>/<tag>.variant_windows.tsv       per (variant of the chosen tiers) x haplotype: fragment fractions
      <region>/<tag>.variant_windows.summary.tsv    per variant x cluster: medians, expected leave, the bin's observed leak
      <region>/<tag>.variant_windows.calibration.tsv per bin x cluster: predicted (read and fragment units) vs observed
Usage: variant_paralog_windows.py <tag> <psv_name> <records.tsv> [--tiers PLP] [--read-len 150] [--step 5]
                                  [--fragments 255,328,384,457] [--unit fragment|read] [--indel-cap 40]
"""
import os
import re
import sys

import numpy as np
import polars as pl

TAG, PSV_NAME, RECORDS = sys.argv[1], sys.argv[2], sys.argv[3]
TIERS = (sys.argv[sys.argv.index("--tiers") + 1] if "--tiers" in sys.argv else "PLP").split(",")
L = int(sys.argv[sys.argv.index("--read-len") + 1]) if "--read-len" in sys.argv else 150
STEP = int(sys.argv[sys.argv.index("--step") + 1]) if "--step" in sys.argv else 5
FRAGS = [int(x) for x in (sys.argv[sys.argv.index("--fragments") + 1] if "--fragments" in sys.argv else "255,328,384,457").split(",")]
UNIT = sys.argv[sys.argv.index("--unit") + 1] if "--unit" in sys.argv else "fragment"
CAP = float(sys.argv[sys.argv.index("--indel-cap") + 1]) if "--indel-cap" in sys.argv else 40.0
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
R = f"{D}/analysis/region/{TAG}"
m = re.fullmatch(r".*_(\w+)_(\d+)_(\d+)$", TAG)
REG_LO, REG_HI = int(m.group(2)), int(m.group(3))

# ---------------------------------------------------------------- pieces from the PAF (A coordinates, 0-based half-open)
paf = f"{R}/{PSV_NAME[:-4] if PSV_NAME.endswith('.tsv') else PSV_NAME}.paf"
pieces = []
for line in open(paf):
    f = line.rstrip("\n").split("\t")
    tags = {t[:2]: t[5:] for t in f[12:]}
    if tags.get("tp") != "P":
        continue
    mm = re.fullmatch(r"(\w+):(\d+)-(\d+)", f[5])
    a_off = int(mm.group(2)) - 1
    pieces.append({"A_chrom": mm.group(1), "A_start": a_off + int(f[7]), "A_end": a_off + int(f[8]), "strand": f[4],
                   "identity": int(f[9]) / int(f[10]), "aln_len": int(f[10])})
pieces = pl.DataFrame(pieces).sort("A_start").with_columns(pl.int_range(1, pl.len() + 1).alias("piece"))
print(f"{pieces.height} aligned pieces of B on A:")
print(pieces)
P_START, P_END = pieces["A_start"].to_numpy(), pieces["A_end"].to_numpy()

# ---------------------------------------------------------------- sites: SNV and indel PSVs with weights
psv = pl.read_csv(f"{R}/{PSV_NAME}", separator="\t").with_columns(pl.col("pos0").cast(pl.Int64))
psv = psv.with_columns(pl.when(pl.col("type") == "snv").then(pl.lit(1.0))
                         .otherwise(pl.min_horizontal(pl.lit(CAP), (6 + pl.when(pl.col("type") == "del").then(pl.col("A_allele").str.len_chars())
                                                                        .otherwise(pl.col("B_allele").str.len_chars())) / 4.0)).alias("w"))
sites = psv.select("pos0", "type", "w").sort("pos0").with_row_index("site")
S_POS, S_W = sites["pos0"].to_numpy(), sites["w"].to_numpy()
print(f"sites: {(sites['type'] == 'snv').sum()} SNV PSVs (w 1), {(sites['type'] != 'snv').sum()} indel PSVs (w {psv.filter(pl.col('type') != 'snv')['w'].min():.1f}-{psv.filter(pl.col('type') != 'snv')['w'].max():.1f})")

# ---------------------------------------------------------------- haplotype x site state matrix: +w matches B, -w matches A, 0 other / NA
al = pl.read_csv(f"{R}/{TAG}.psv_alleles.tsv", separator="\t", infer_schema_length=10000).filter(pl.col("type") == "psv")
haps = al.select("assembly", "cluster", "mode", "leak_frac").unique().sort("assembly").with_row_index("h")
st = al.select("assembly", "pos0", "carries").with_columns(pl.col("pos0").cast(pl.Int64))
ip = f"{R}/{TAG}.psv_indels.tsv"
if os.path.exists(ip):
    st = pl.concat([st, pl.read_csv(ip, separator="\t").select("assembly", pl.col("pos0").cast(pl.Int64), pl.col("state").alias("carries"))])
else:
    print("NOTE no psv_indels.tsv: indel PSVs are scored as unknown (0) for every haplotype")
st = (st.join(haps.select("assembly", "h"), on="assembly").join(sites.select("pos0", "site", "w"), on="pos0")
        .with_columns(pl.when(pl.col("carries") == "B").then(pl.col("w")).when(pl.col("carries") == "A").then(-pl.col("w")).otherwise(0.0).alias("v")))
H = np.zeros((haps.height, sites.height), dtype=np.float64)
H[st["h"].to_numpy(), st["site"].to_numpy()] = st["v"].to_numpy()
print(f"{haps.height} haplotypes x {sites.height} sites")

# ---------------------------------------------------------------- fragments (or reads) over the region
starts = np.arange(REG_LO - max(FRAGS), REG_HI + 1, STEP)
units = []      # (start, frag_len, mate1_lo, mate1_hi, mate2_lo, mate2_hi)
if UNIT == "fragment":
    for F in FRAGS:
        for s in starts:
            units.append((s, F, s, s + L, s + F - L, s + F))
else:
    for s in starts:
        units.append((s, L, s, s + L, s, s + L))
U = np.array(units, dtype=np.int64)
u_start, u_end = U[:, 0], U[:, 0] + U[:, 1]
# inside one piece?
inside = np.zeros(len(U), dtype=bool)
for a, b in zip(P_START, P_END):
    inside |= (u_start >= a) & (u_end <= b)
# incidence of sites in the sequenced spans (mate1 U mate2)
inc = np.zeros((len(U), len(S_POS)), dtype=np.float64)
for j, p in enumerate(S_POS):
    inc[:, j] = ((p >= U[:, 2]) & (p < U[:, 3])) | ((p >= U[:, 4]) & (p < U[:, 5]))
net = H @ inc.T                                   # haplotypes x units, net mismatch-equivalents in favour of B
dec = np.where(net > 0, 1, np.where(net < 0, -1, 0))   # 1 prefer_B, 0 tie, -1 prefer_A
dec = np.where(inside[None, :], dec, -2)             # -2 no full B counterpart -> stays
print(f"{len(U)} {UNIT}s scored ({inside.sum()} inside a piece)")


def fractions(mask_units):
    d = dec[:, mask_units]
    n = d.shape[1]
    return {"n_units": n, "frac_no_paralog": (d == -2).mean(1), "frac_prefer_B": (d == 1).mean(1), "frac_tie": (d == 0).mean(1),
            "frac_prefer_A": (d == -1).mean(1)}


# ---------------------------------------------------------------- 3. calibration: predicted leak per bin x cluster vs observed
mid1 = (U[:, 2] + U[:, 3]) // 2; mid2 = (U[:, 4] + U[:, 5]) // 2
leave = np.where(dec == 1, 1.0, np.where(dec == 0, 0.5, 0.0))     # per haplotype x unit
rows = []
for b in range(REG_LO, REG_HI, 1000):
    mates = ((mid1 // 1000 * 1000) == b).astype(float) + ((mid2 // 1000 * 1000) == b).astype(float) * (UNIT == "fragment")
    if mates.sum() == 0:
        continue
    pred = (leave * mates[None, :]).sum(1) / mates.sum()        # per haplotype
    for cl in haps["cluster"].drop_nulls().unique().to_list():
        idx = haps.filter(pl.col("cluster") == cl)["h"].to_numpy()
        rows.append({"bin_start": b, "cluster": cl, "predicted_leak": float(pred[idx].mean()), "n_hap": int(len(idx))})
cal = pl.DataFrame(rows)
alr = pl.read_csv(f"{R}/{TAG}.along_region.tsv", separator="\t").select(pl.col("ref_bin").alias("bin_start"), "cluster", pl.col("mean_so_frac").alias("observed_leak"))
cal = cal.join(alr, on=["bin_start", "cluster"], how="left").with_columns(pl.lit(UNIT).alias("unit")).sort(["bin_start", "cluster"])
cal.write_csv(f"{R}/{TAG}.variant_windows.calibration.{UNIT}.tsv", separator="\t")
ok = cal.filter(pl.col("observed_leak").is_not_null())
r = np.corrcoef(ok["predicted_leak"].to_numpy(), ok["observed_leak"].to_numpy())[0, 1]
with pl.Config(tbl_rows=300, tbl_width_chars=200, float_precision=3):
    print(f"\n=== calibration ({UNIT} unit): predicted vs observed leak per bin x cluster; Pearson r = {r:.3f} over {ok.height} bin-cluster cells ===")
    wide = (ok.pivot(values=["predicted_leak", "observed_leak"], index="bin_start", on="cluster", aggregate_function="first").sort("bin_start"))
    print(wide.filter(pl.any_horizontal([pl.col(c) >= 0.02 for c in wide.columns if c != "bin_start"])))

# ---------------------------------------------------------------- 1. + 2. the records
rec = pl.read_csv(RECORDS, separator="\t", infer_schema_length=10000, schema_overrides={"variation_id": pl.Utf8, "rs": pl.Utf8, "contig": pl.Utf8})
rec = rec.with_columns((pl.col("pos") - 1).cast(pl.Int64).alias("pos0"))
snv_pos = psv.filter(pl.col("type") == "snv")["pos0"].to_list(); indel_pos = psv.filter(pl.col("type") != "snv")["pos0"].to_list()
REACH = max(FRAGS) if UNIT == "fragment" else L
vrows = []
for rr in rec.iter_rows(named=True):
    p0 = rr["pos0"]
    hit = pieces.filter((pl.col("A_start") <= p0) & (pl.col("A_end") > p0))
    pc = hit.row(0, named=True) if hit.height else None
    near_l = max([x for x in snv_pos if x < p0], default=None); near_r = min([x for x in snv_pos if x > p0], default=None)
    vrows.append({"pos": rr["pos"], "variation_id": rr["variation_id"], "tier": rr["tier"], "sig_class": rr["sig_class"], "exon": rr.get("exon"),
                  "bin_start": rr["bin_start"], "bin_status": rr.get("status"), "in_piece": pc is not None,
                  "piece": None if pc is None else pc["piece"], "piece_identity": None if pc is None else pc["identity"],
                  "dist_to_piece_start": None if pc is None else p0 - pc["A_start"], "dist_to_piece_end": None if pc is None else pc["A_end"] - 1 - p0,
                  "n_snv_psv_within_reach": sum(1 for x in snv_pos if abs(x - p0) < REACH), "n_indel_psv_within_reach": sum(1 for x in indel_pos if abs(x - p0) < REACH),
                  "nearest_snv_psv_left_bp": None if near_l is None else p0 - near_l, "nearest_snv_psv_right_bp": None if near_r is None else near_r - p0,
                  "is_itself_psv": p0 in set(snv_pos) | set(indel_pos)})
vp = pl.DataFrame(vrows)
vp.write_csv(f"{R}/{TAG}.variant_pieces.tsv", separator="\t")
with pl.Config(tbl_rows=200, tbl_width_chars=260):
    print(f"\n=== records by tier: inside an aligned piece ===")
    print(vp.group_by("tier").agg(pl.len().alias("n"), pl.col("in_piece").sum().alias("in_piece")).sort("tier"))
    print(f"\n=== the {'/'.join(TIERS)} records (reach = {REACH} bp) ===")
    print(vp.filter(pl.col("tier").is_in(TIERS)).select("pos", "sig_class", "exon", "bin_start", "bin_status", "in_piece", "piece", "piece_identity",
                                                         "dist_to_piece_start", "dist_to_piece_end", "n_snv_psv_within_reach", "n_indel_psv_within_reach",
                                                         "nearest_snv_psv_left_bp", "nearest_snv_psv_right_bp"))

targets = vp.filter(pl.col("tier").is_in(TIERS)).select("pos", "variation_id", "bin_start", "exon").with_columns((pl.col("pos") - 1).alias("pos0"))
out = []
for t in targets.iter_rows(named=True):
    p0 = t["pos0"]
    cov = ((p0 >= U[:, 2]) & (p0 < U[:, 3])) | ((p0 >= U[:, 4]) & (p0 < U[:, 5]))       # a sequenced base of the unit covers the variant
    fr = fractions(cov)
    for i in range(haps.height):
        out.append({"pos": t["pos"], "variation_id": t["variation_id"], "exon": t["exon"], "bin_start": t["bin_start"], "assembly": haps["assembly"][i],
                    "cluster": haps["cluster"][i], "mode": haps["mode"][i], "leak_frac": haps["leak_frac"][i], "n_units": fr["n_units"],
                    "frac_no_paralog": float(fr["frac_no_paralog"][i]), "frac_prefer_B": float(fr["frac_prefer_B"][i]), "frac_tie": float(fr["frac_tie"][i]),
                    "frac_prefer_A": float(fr["frac_prefer_A"][i])})
per = pl.DataFrame(out).with_columns((pl.col("frac_prefer_B") + 0.5 * pl.col("frac_tie")).alias("expected_leave_frac"))
per.write_csv(f"{R}/{TAG}.variant_windows.tsv", separator="\t")
summ = (per.group_by("pos", "variation_id", "exon", "bin_start", "cluster").agg(
            pl.len().alias("n_hap"), pl.col("frac_no_paralog").mean().alias("frac_no_paralog"),
            pl.col("frac_prefer_B").median().alias("prefer_B_q50"), pl.col("frac_tie").median().alias("tie_q50"), pl.col("frac_prefer_A").median().alias("prefer_A_q50"),
            pl.col("expected_leave_frac").mean().alias("expected_leave_mean"), pl.col("expected_leave_frac").quantile(0.1).alias("expected_leave_q10"),
            pl.col("expected_leave_frac").quantile(0.9).alias("expected_leave_q90"), (pl.col("frac_prefer_B") > 0).sum().alias("n_hap_any_prefer_B"))
          .join(alr, on=["bin_start", "cluster"], how="left").with_columns(pl.lit(UNIT).alias("unit")).sort(["pos", "cluster"]))
summ.write_csv(f"{R}/{TAG}.variant_windows.summary.tsv", separator="\t")
bymode = (per.group_by("pos", "exon", "mode").agg(pl.len().alias("n_hap"), pl.col("frac_prefer_B").median().alias("prefer_B_q50"), pl.col("frac_tie").median().alias("tie_q50"),
                                                pl.col("frac_prefer_A").median().alias("prefer_A_q50"), pl.col("expected_leave_frac").mean().alias("expected_leave_mean")).sort(["pos", "mode"]))
with pl.Config(tbl_rows=200, tbl_width_chars=260, float_precision=3):
    print(f"\n=== per variant x cluster ({UNIT} unit): {UNIT}s whose sequenced bases cover the variant; expected leave vs the bin's observed leak ===")
    print(summ.select("pos", "exon", "bin_start", "cluster", "n_hap", "frac_no_paralog", "prefer_B_q50", "tie_q50", "prefer_A_q50",
                      "expected_leave_mean", "expected_leave_q10", "expected_leave_q90", "observed_leak", "n_hap_any_prefer_B"))
    print("\n=== per variant x read-flow mode ===")
    print(bymode)
print(f"\n-> {R}/{TAG}.variant_pieces.tsv\n-> {R}/{TAG}.variant_windows.tsv\n-> {R}/{TAG}.variant_windows.summary.tsv\n-> {R}/{TAG}.variant_windows.calibration.{UNIT}.tsv")
