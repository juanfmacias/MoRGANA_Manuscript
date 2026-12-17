"""Score MoRGANA's per-read region re-simulation at chosen GRCh38 positions: of the production lattice mates whose
ORIGIN covers the position, where did each land?

Juan, 2026-09-12: are the ClinVar P/LP positions themselves positions reads flow FROM to the paralog? MoRGANA's
development workflow `region_reads` (MoRGANA_Data/Standardized_Workflows_Dev/region_reads, 2026-09-12) re-emits the
production reads for the donor segments whose flow enters a GRCh38 window and keeps the per-mate landings
(byte-identical tiles: same stride / phases / fragment presets / aligner as the graphs). This script is the GOSSAMER
side: it puts each GRCh38 position onto the haplotype's donor coordinates through the assembly-to-GRCh38 PAF (cs
walk, target -> query), selects the mates whose own sequenced interval covers that donor base (read1 = [fs, fs+L),
read2 = [fe-L, fe) of the fragment in the read name, 1-based per MoRGANA's note; the convention is self-checked on
the donor2donor arm, where a correctly placed mate lands on its own start), and classifies each mate's donor2ref
landing as
    locus      inside the locus window (± pad)         paralog    inside the paralog window (± pad)
    elsewhere  aligned anywhere else                   unmapped   chrom '*'
twice: by the PRIMARY placement, and with the graph's own rule for MAPQ0 reads (split_mapq0 all-xa: a MAPQ0 mate's
mass is shared equally between its primary and every XA placement), which is what the transport graph counts. The
donor2donor arm of the same mates is classified home (landing on the origin contig within pad of the mate's own
start) / away. Per position and haplotype the counts and fractions are set beside the paired-fragment model's
expected leave (variant_windows.tsv) and the bin's observed leak for the haplotype's cluster (along_region.tsv).

EMITS <out_dir>/<assembly>.positions.tsv (per position), <out_dir>/<assembly>.<pos>.mates.tsv (every covering mate,
      both arms), and <out_dir>/region_reads.positions.tsv (all haplotypes given) with --rollup
Usage: region_reads_score.py <region_reads_dir> <assembly>[,<assembly>...] <records.tsv> <out_dir>
                             --tag SORD_chr15_45023000_45078000 --locus chr15:45023000-45078000 --paralog chr15:44820000-44862000
                             [--tiers PLP] [--read-len 150] [--pad 500] [--rollup]
"""
import glob
import os
import re
import sys

import polars as pl

RR, ASMS, RECORDS, OUT = sys.argv[1].rstrip("/"), sys.argv[2].split(","), sys.argv[3], sys.argv[4].rstrip("/")


def arg(name, default=None):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


TAG = arg("--tag"); LOCUS = arg("--locus"); PARALOG = arg("--paralog")
TIERS = arg("--tiers", "PLP").split(","); L = int(arg("--read-len", 150)); PAD = int(arg("--pad", 500))
# --paf: use this assembly-to-GRCh38 PAF instead of the production one from the manifests (a MUTANT assembly's own
#        PAF, whose coordinates carry the edits' shifts); --model-as: join the paired-fragment model of this wild-type
#        assembly beside a mutant's rows (the model was built on wild-type alleles, so it is the wild-type expectation)
PAF_OVERRIDE = arg("--paf"); MODEL_AS = arg("--model-as")
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
REG = f"{D}/analysis/region/{TAG}"
MANIFESTS = [f"{D}/Parameters/hprc_r2_manifest.tsv", f"{D}/Parameters/hprc_r2_new268_manifest.tsv"]
os.makedirs(OUT, exist_ok=True)
tok = re.compile(r"(:[0-9]+|=[A-Za-z]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


def region(s):
    m = re.fullmatch(r"(\w+):(\d+)-(\d+)", s)
    return m.group(1), int(m.group(2)), int(m.group(3))


LCHR, LLO, LHI = region(LOCUS); PCHR, PLO, PHI = region(PARALOG)


def paf_of(asm):
    if PAF_OVERRIDE:
        if not os.path.exists(PAF_OVERRIDE):
            raise SystemExit(f"--paf not found: {PAF_OVERRIDE}")
        return PAF_OVERRIDE
    for mf in MANIFESTS:
        for line in open(mf):
            f = line.rstrip("\n").split("\t")
            if f[0] == asm:
                batch = os.path.dirname(os.path.dirname(os.path.dirname(f[1])))
                p = f"{batch}/paf/{asm}.hg38.primary25.asm10.paf"
                if os.path.exists(p):
                    return p
    raise SystemExit(f"no PAF for {asm}")


def target_to_query(paf, chrom, positions):
    """{target_pos0: (query_contig, query_pos0, strand)} through the primary records' cs walk; positions the
    haplotype deletes map to None."""
    want = sorted(positions); out = {}
    for line in open(paf):
        f = line.split("\t", 12)
        if f[5] != chrom:
            continue
        ts, te = int(f[7]), int(f[8])
        if te <= want[0] or ts > want[-1]:
            continue
        full = line.rstrip("\n").split("\t")
        tags = {t[:2]: t[5:] for t in full[12:]}
        if tags.get("tp") != "P":
            continue
        qname, qs, qe, strand = full[0], int(full[2]), int(full[3]), full[4]
        here = [p for p in want if ts <= p < te]
        if not here:
            continue
        t = ts; q = 0
        for m in tok.finditer(tags["cs"]):
            tk = m.group(0)
            if tk[0] in ":=":
                n = int(tk[1:]) if tk[0] == ":" else len(tk) - 1
                for p in here:
                    if t <= p < t + n:
                        qo = q + (p - t)
                        out[p] = (qname, qs + qo if strand == "+" else qe - 1 - qo, strand)
                t += n; q += n
            elif tk[0] == "*":
                for p in here:
                    if p == t:
                        out[p] = (qname, qs + q if strand == "+" else qe - 1 - q, strand)
                t += 1; q += 1
            elif tk[0] == "-":
                n = len(tk) - 1
                for p in here:
                    if t <= p < t + n:
                        out[p] = None
                t += n
            elif tk[0] == "+":
                q += len(tk) - 1
    return out


def parse_origin(name):
    parts = name.split("_")
    return ["_".join(parts[:-5]), parts[-5], parts[-4]]


def xa_places(xa):
    if xa is None or xa == "NA" or xa == "":
        return []
    out = []
    for e in xa.strip(";").split(";"):
        c, p, _cig, _nm = e.split(",")
        out.append((c, abs(int(p)) - 1))
    return out


def classify(chrom, pos0):
    if chrom == "*":
        return "unmapped"
    if chrom == LCHR and LLO - PAD <= pos0 < LHI + PAD:
        return "locus"
    if chrom == PCHR and PLO - PAD <= pos0 < PHI + PAD:
        return "paralog"
    return "elsewhere"


rec = pl.read_csv(RECORDS, separator="\t", infer_schema_length=10000, schema_overrides={"variation_id": pl.Utf8, "rs": pl.Utf8, "contig": pl.Utf8})
targets = rec.filter(pl.col("tier").is_in(TIERS)).select("pos", "variation_id", "exon", "bin_start").sort("pos")
P0 = [p - 1 for p in targets["pos"].to_list()]
model = None
vw = f"{REG}/{TAG}.variant_windows.tsv"
if os.path.exists(vw):
    model = pl.read_csv(vw, separator="\t", infer_schema_length=10000).select("assembly", "pos", "cluster", "mode", "leak_frac", "expected_leave_frac")
alr = pl.read_csv(f"{REG}/{TAG}.along_region.tsv", separator="\t").select(pl.col("ref_bin").alias("bin_start"), "cluster", pl.col("mean_so_frac").alias("observed_bin_leak_cluster"))

all_rows = []
for asm in ASMS:
    paf = paf_of(asm)
    dmap = target_to_query(paf, LCHR, P0)
    files = sorted(glob.glob(f"{RR}/{asm}/phase*/landings.tsv.gz"))
    if not files:
        print(f"[{asm}] no landings yet -- skipped", flush=True); continue
    # unmapped mates carry NA in pos / mapq / NM (and XA is NA when there are no alternatives)
    lan = pl.concat([pl.read_csv(f, separator="\t", null_values=["NA"],
                                 schema_overrides={"XA": pl.Utf8, "chrom": pl.Utf8, "read_name": pl.Utf8, "pos": pl.Int64, "mapq": pl.Int64, "NM": pl.Int64})
                     for f in files])
    o = lan["read_name"].map_elements(parse_origin, return_dtype=pl.List(pl.Utf8))
    lan = lan.with_columns(o.list.get(0).alias("o_contig"), o.list.get(1).cast(pl.Int64).alias("fs"), o.list.get(2).cast(pl.Int64).alias("fe"))
    # mate's own interval (0-based half-open): read1 [fs-1, fs-1+L), read2 [fe-L, fe)
    lan = lan.with_columns(pl.when(pl.col("mate") == 1).then(pl.col("fs") - 1).otherwise(pl.col("fe") - L).alias("m_start"))
    lan = lan.with_columns((pl.col("m_start") + L).alias("m_end"), (pl.col("pos") - 1).alias("pos0"))
    # self-check of the origin convention on the donor2donor arm: landing start minus own start, on the origin contig
    dd = lan.filter((pl.col("arm") == "donor2donor") & (pl.col("chrom") == pl.col("o_contig")))
    off = (dd["pos0"] - dd["m_start"]).value_counts().sort("count", descending=True).head(3)
    print(f"[{asm}] {lan.height:,} mate rows from {len(files)} phases; donor2donor landing-start minus own-start, top values: {off.to_dicts()}", flush=True)
    for t, p0 in zip(targets.iter_rows(named=True), P0):
        d = dmap.get(p0)
        base = {"assembly": asm, "pos": t["pos"], "variation_id": t["variation_id"], "exon": t["exon"], "bin_start": t["bin_start"]}
        if d is None:
            all_rows.append({**base, "donor_contig": None, "donor_pos0": None, "donor_strand": None, "n_mates": 0}); continue
        dc, dp, dstrand = d
        cov = lan.filter((pl.col("o_contig") == dc) & (pl.col("m_start") <= dp) & (pl.col("m_end") > dp))
        r = cov.filter(pl.col("arm") == "donor2ref")
        s = cov.filter(pl.col("arm") == "donor2donor")
        cls, mass_par, mass_loc, tie, par_pos = [], [], [], [], []
        for row in r.iter_rows(named=True):
            c = classify(row["chrom"], row["pos0"]); cls.append(c)
            if c == "paralog":
                par_pos.append(row["pos0"])
            if row["mapq"] == 0 and row["XA"] not in (None, "NA", ""):
                places = [(row["chrom"], row["pos0"])] + xa_places(row["XA"])
                k = [classify(cc, pp) for cc, pp in places]
                mass_par.append(k.count("paralog") / len(k)); mass_loc.append(k.count("locus") / len(k)); tie.append(("paralog" in k) and ("locus" in k))
            else:
                mass_par.append(1.0 if c == "paralog" else 0.0); mass_loc.append(1.0 if c == "locus" else 0.0); tie.append(False)
        n = len(cls)
        home = s.filter((pl.col("chrom") == pl.col("o_contig")) & ((pl.col("pos0") - pl.col("m_start")).abs() <= PAD)).height
        all_rows.append({**base, "donor_contig": dc, "donor_pos0": dp, "donor_strand": dstrand, "n_mates": n,
                         "n_locus": cls.count("locus"), "n_paralog": cls.count("paralog"), "n_elsewhere": cls.count("elsewhere"), "n_unmapped": cls.count("unmapped"),
                         "n_mapq0": int((r["mapq"] == 0).sum()) if n else 0, "n_tie_locus_paralog": sum(tie),
                         "frac_paralog_primary": (cls.count("paralog") / n) if n else None, "frac_paralog_mass_allxa": (sum(mass_par) / n) if n else None,
                         "frac_locus_mass_allxa": (sum(mass_loc) / n) if n else None,
                         "paralog_landing_pos_min": min(par_pos) if par_pos else None, "paralog_landing_pos_max": max(par_pos) if par_pos else None,
                         "n_mates_donor2donor": s.height, "frac_away_donor2donor": (1 - home / s.height) if s.height else None})
        cov.with_columns(pl.lit(t["pos"]).alias("target_pos")).write_csv(f"{OUT}/{asm}.{t['pos']}.mates.tsv", separator="\t")
    pl.DataFrame([x for x in all_rows if x["assembly"] == asm]).write_csv(f"{OUT}/{asm}.positions.tsv", separator="\t")

res = pl.DataFrame(all_rows)
if model is not None:
    if MODEL_AS:   # a mutant run: the model row of its wild-type assembly is the wild-type expectation
        model = model.filter(pl.col("assembly") == MODEL_AS).with_columns(pl.lit(ASMS[0]).alias("assembly"))
    res = res.join(model, on=["assembly", "pos"], how="left").join(alr, on=["bin_start", "cluster"], how="left")
res = res.sort(["pos", "assembly"])
if "--rollup" in sys.argv:
    res.write_csv(f"{OUT}/region_reads.positions.tsv", separator="\t")
with pl.Config(tbl_rows=200, tbl_width_chars=260, float_precision=3):
    print("\n=== per position x haplotype: mates whose origin covers the position (donor2ref), landing fractions; model beside ===")
    print(res.select([c for c in ["pos", "exon", "assembly", "cluster", "mode", "n_mates", "n_locus", "n_paralog", "n_elsewhere", "n_unmapped", "n_mapq0",
                                  "frac_paralog_primary", "frac_paralog_mass_allxa", "expected_leave_frac", "observed_bin_leak_cluster", "frac_away_donor2donor"] if c in res.columns]))
    if "n_paralog" in res.columns:
        print("\n=== matrix: frac_paralog_mass_allxa, position x haplotype ===")
        print(res.pivot(values="frac_paralog_mass_allxa", index=["pos", "exon"], on="assembly", aggregate_function="first").sort("pos"))
print(f"\n-> {OUT}")
