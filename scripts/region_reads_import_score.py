"""The OTHER direction: do PARALOG-origin reads land in the LOCUS, and what allele do they bring with them?

FATA, 2026-10-05, via Juan: the SORD analysis "only looked assuming reads flow from SORD to SORD2P, whereas
the opposite is what happens". Correct for the variant layer. `region_reads_score.py` scores mates whose
ORIGIN covers a locus position and asks where they land — evidence LEAVING. This script is its mirror: it
takes each locus position's homologous PARALOG position, selects the mates originating THERE, and asks how
many land in the locus — evidence ARRIVING, and arriving with the wrong copy's alleles.

WHY THE DIRECTIONS ARE NOT INTERCHANGEABLE, and why this one is arguably worse for a variant call:

    leaking   removes evidence   a real variant loses read support in proportion to the position's flow
    importing adds WRONG evidence   paralog reads carry the PARALOG's base at every paralog-specific site,
                                    so they can manufacture a false variant or mask a real one

And the import is not the smaller effect here: on SORD the bin-level sink-side import from SORD2P runs
0.086 / 0.038 / 0.040 / 0.055 by pCLAI cluster against a donor2ref leak of 0.084 / 0.044 / 0.044 / 0.041 --
equal in c1 and 34 % larger in c4.

THE DANGEROUS CASE THIS REPORTS EXPLICITLY. If the paralog's base at the homologous position EQUALS the
ClinVar ALT, then an imported read is indistinguishable from a read carrying the pathogenic allele, and the
import rate is a false-positive rate. `alt_mimicked_by_paralog` is that flag. If the paralog's base merely
differs from the locus reference, imports inflate an apparent non-reference fraction at a position that is
not the ClinVar site -- noise, not a mimic.

MAPPING. locus GRCh38 position -> paralog GRCh38 position through the locus-vs-paralog PAF's cs walk (the
same `psv.*.paf` the PSV table was built from; its query is the paralog window and its target the locus
window, both in window-local coordinates, usually strand '-'), then paralog GRCh38 -> the haplotype's donor
coordinates through the assembly-to-GRCh38 PAF. Positions the alignment does not cover, or the haplotype
deletes, are reported as such and not silently dropped.

THE FOUR HELPERS BELOW ARE COPIED VERBATIM from region_reads_score.py (cs walk, origin parsing, XA
expansion, landing classification) rather than refactored into a shared module: that script's outputs are
already published in the ELN and in Figure 8, and a mechanical refactor of a validated script to serve a new
one is a risk with no analytical payoff. They must stay in sync; see the Open item in the SORD case doc.

EMITS <out>/<assembly>.import_positions.tsv and, with --rollup, <out>/region_reads.import_positions.tsv
Usage: region_reads_import_score.py <region_reads_dir> <asm>[,<asm>...] <records.tsv> <out_dir>
                                    --tag <tag> --locus chr:lo-hi --paralog chr:lo-hi --pair-paf <psv paf>
                                    [--psv <psv tsv>] [--tiers PLP] [--read-len 150] [--pad 500] [--rollup]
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
PAIR_PAF = arg("--pair-paf"); PSV = arg("--psv")
TIERS = arg("--tiers", "PLP").split(","); L = int(arg("--read-len", 150)); PAD = int(arg("--pad", 500))
D = "/scratch/twlab/Juan/GOSSAMER_Data/hprc_r2_lattice"
MANIFESTS = [f"{D}/Parameters/hprc_r2_manifest.tsv", f"{D}/Parameters/hprc_r2_new268_manifest.tsv"]
os.makedirs(OUT, exist_ok=True)
tok = re.compile(r"(:[0-9]+|=[A-Za-z]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")


def region(s):
    m = re.fullmatch(r"([\w.]+):(\d+)-(\d+)", s)
    return m.group(1), int(m.group(2)), int(m.group(3))


LCHR, LLO, LHI = region(LOCUS); PCHR, PLO, PHI = region(PARALOG)


# ---------------------------------------------------------------- copied verbatim, see the docstring
def paf_of(asm):
    for mf in MANIFESTS:
        for line in open(mf):
            f = line.rstrip("\n").split("\t")
            if f[0] == asm:
                batch = os.path.dirname(os.path.dirname(os.path.dirname(f[1])))
                p = f"{batch}/paf/{asm}.hg38.primary25.asm10.paf"
                if os.path.exists(p):
                    return p
    raise SystemExit(f"no PAF for {asm}")


def target_to_query(paf, chrom, positions, t_off=0, q_off=0, name_filter=None):
    """{target_pos0: (query_name, query_pos0, strand)} through the primary records' cs walk.

    t_off / q_off shift window-local PAF coordinates onto the chromosome, which the locus-vs-paralog PAF
    needs (its sequences are named 'chr15:44820001-44862000' and its coordinates start at 0 in that window)
    and the assembly PAF does not.
    """
    want = sorted(positions); out = {}
    if not want:
        return out
    for line in open(paf):
        full = line.rstrip("\n").split("\t")
        if len(full) < 13:
            continue
        tname = full[5]
        if name_filter is None:
            if tname != chrom:
                continue
        elif name_filter not in tname:
            continue
        ts, te = int(full[7]) + t_off, int(full[8]) + t_off
        if te <= want[0] or ts > want[-1]:
            continue
        tags = {t[:2]: t[5:] for t in full[12:]}
        if tags.get("tp") != "P" or "cs" not in tags:
            continue
        qname, qs, qe, strand = full[0], int(full[2]) + q_off, int(full[3]) + q_off, full[4]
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
    if xa is None or xa in ("NA", ""):
        return []
    return [(e.split(",")[0], abs(int(e.split(",")[1])) - 1) for e in xa.strip(";").split(";")]


def classify(chrom, pos0):
    if chrom == "*":
        return "unmapped"
    if chrom == LCHR and LLO - PAD <= pos0 < LHI + PAD:
        return "locus"
    if chrom == PCHR and PLO - PAD <= pos0 < PHI + PAD:
        return "paralog"
    return "elsewhere"


# ---------------------------------------------------------------- locus position -> paralog position
rec = pl.read_csv(RECORDS, separator="\t", infer_schema_length=10000,
                  schema_overrides={"variation_id": pl.Utf8, "rs": pl.Utf8, "contig": pl.Utf8,
                                    "ref": pl.Utf8, "alt": pl.Utf8})
targets = rec.filter(pl.col("tier").is_in(TIERS)).select("pos", "variation_id", "exon", "bin_start",
                                                         "ref", "alt").sort("pos")
P0 = [p - 1 for p in targets["pos"].to_list()]
print(f"{targets.height} {'/'.join(TIERS)} records at {len(P0)} positions", flush=True)

#: the locus-vs-paralog PAF is window-local: its target is named '<chr>:<lo+1>-<hi>' and starts at 0, so the
#: walk needs both offsets. Target = locus, query = paralog (checked by name, not assumed).
pair = target_to_query(PAIR_PAF, LCHR, P0, t_off=LLO, q_off=PLO, name_filter=f"{LCHR}:{LLO + 1}-")
n_in = sum(1 for p in P0 if pair.get(p) is not None)
print(f"locus->paralog through {os.path.basename(PAIR_PAF)}: {n_in} of {len(P0)} positions have a paralog "
      f"counterpart ({len(P0) - n_in} fall outside every aligned piece, or in a gap)", flush=True)

#: paralog base at the counterpart, where the two copies differ. The PSV table lists ONLY differing sites,
#: so a position absent from it is one where the paralog carries the same base as the locus reference --
#: an imported read there is invisible, which is itself worth stating.
psv = {}
if PSV and os.path.exists(PSV):
    t = pl.read_csv(PSV, separator="\t", infer_schema_length=10000)
    for r in t.iter_rows(named=True):
        psv[int(r["pos0"])] = (r.get("A_allele"), r.get("B_allele"), r.get("type"))
    print(f"{len(psv):,} paralog-specific sites loaded", flush=True)

all_rows = []
for asm in ASMS:
    #: CHECK FOR DATA BEFORE RESOLVING METADATA. The first run passed a `Logs` directory as a haplotype
    #: (it sits alongside them under the region_reads root) and died in paf_of on the TENTH assembly,
    #: throwing away nine haplotypes' work for a name that was never a haplotype. A missing PAF for
    #: something with no landings is not an error, it is not an assembly.
    files = sorted(glob.glob(f"{RR}/{asm}/phase*/landings.tsv.gz"))
    if not files:
        print(f"[{asm}] no landings -- skipped", flush=True)
        continue
    try:
        apaf = paf_of(asm)
    except SystemExit as e:
        print(f"[{asm}] {e} -- skipped", flush=True)
        continue
    #: map the PARALOG positions (not the locus ones) onto this haplotype's contigs
    pp = sorted({v[1] for v in pair.values() if v is not None})
    dmap = target_to_query(apaf, PCHR, pp)
    lan = pl.concat([pl.read_csv(f, separator="\t", null_values=["NA"],
                                 schema_overrides={"XA": pl.Utf8, "chrom": pl.Utf8, "read_name": pl.Utf8,
                                                   "pos": pl.Int64, "mapq": pl.Int64, "NM": pl.Int64})
                     for f in files])
    o = lan["read_name"].map_elements(parse_origin, return_dtype=pl.List(pl.Utf8))
    lan = lan.with_columns(o.list.get(0).alias("o_contig"), o.list.get(1).cast(pl.Int64).alias("fs"),
                           o.list.get(2).cast(pl.Int64).alias("fe"))
    lan = lan.with_columns(pl.when(pl.col("mate") == 1).then(pl.col("fs") - 1)
                             .otherwise(pl.col("fe") - L).alias("m_start"))
    lan = lan.with_columns((pl.col("m_start") + L).alias("m_end"), (pl.col("pos") - 1).alias("pos0"))

    #: IS THE PARALOG-ORIGIN READ SET EVEN PRESENT? The re-emission covered the donor segments feeding the
    #: GRCh38 window, which spans both copies -- but that is a claim to check, not to assume. If no mate
    #: originates at the paralog counterparts, this analysis has no data and must say so rather than
    #: report zeros that look like a finding.
    n_par_origin = 0
    for t_, p0 in zip(targets.iter_rows(named=True), P0):
        v = pair.get(p0)
        base = {"assembly": asm, "pos": t_["pos"], "variation_id": t_["variation_id"], "exon": t_["exon"],
                "bin_start": t_["bin_start"], "ref": t_["ref"], "alt": t_["alt"]}
        if v is None:
            all_rows.append({**base, "paralog_pos0": None, "status": "no_aligned_counterpart"})
            continue
        _, ppos, pstrand = v
        a, b, ty = psv.get(p0, (None, None, None))
        mim = (b is not None and t_["alt"] is not None and b.upper() == str(t_["alt"]).upper())
        d = dmap.get(ppos)
        if d is None:
            all_rows.append({**base, "paralog_pos0": ppos, "paralog_allele": b, "psv_type": ty,
                             "alt_mimicked_by_paralog": mim, "status": "counterpart_absent_in_haplotype"})
            continue
        dc, dp, _ds = d
        cov = lan.filter((pl.col("o_contig") == dc) & (pl.col("m_start") <= dp) & (pl.col("m_end") > dp)
                         & (pl.col("arm") == "donor2ref"))
        n_par_origin += cov.height
        cls, mass_loc = [], []
        for row in cov.iter_rows(named=True):
            c = classify(row["chrom"], row["pos0"]); cls.append(c)
            if row["mapq"] == 0 and row["XA"] not in (None, "NA", ""):
                places = [(row["chrom"], row["pos0"])] + xa_places(row["XA"])
                k = [classify(cc, qq) for cc, qq in places]
                mass_loc.append(k.count("locus") / len(k))
            else:
                mass_loc.append(1.0 if c == "locus" else 0.0)
        n = len(cls)
        all_rows.append({**base, "paralog_pos0": ppos, "paralog_strand": pstrand, "paralog_allele": b,
                         "psv_type": ty, "alt_mimicked_by_paralog": mim, "status": "scored",
                         "n_paralog_origin_mates": n, "n_landing_locus": cls.count("locus"),
                         "n_landing_paralog": cls.count("paralog"),
                         "n_landing_elsewhere": cls.count("elsewhere"),
                         "frac_import_to_locus_primary": (cls.count("locus") / n) if n else None,
                         "frac_import_to_locus_mass_allxa": (sum(mass_loc) / n) if n else None})
    print(f"[{asm}] {lan.height:,} mate rows; {n_par_origin:,} mates originate at a paralog counterpart",
          flush=True)
    pl.DataFrame([x for x in all_rows if x["assembly"] == asm], infer_schema_length=None) \
      .write_csv(f"{OUT}/{asm}.import_positions.tsv", separator="\t")

res = pl.DataFrame(all_rows, infer_schema_length=None).sort(["pos", "assembly"])
if "--rollup" in sys.argv:
    res.write_csv(f"{OUT}/region_reads.import_positions.tsv", separator="\t")

with pl.Config(tbl_rows=250, tbl_width_chars=250, float_precision=3):
    print("\n=== IMPORT: of the mates originating at the PARALOG counterpart, what fraction land in the LOCUS ===")
    print(res.select([c for c in ["pos", "exon", "assembly", "paralog_pos0", "paralog_allele", "alt",
                                  "alt_mimicked_by_paralog", "status", "n_paralog_origin_mates",
                                  "n_landing_locus", "frac_import_to_locus_mass_allxa"] if c in res.columns]))
    if "alt_mimicked_by_paralog" in res.columns:
        mim = res.filter(pl.col("alt_mimicked_by_paralog"))
        print(f"\n*** positions where the PARALOG'S OWN BASE EQUALS THE CLINVAR ALT: "
              f"{mim.select('pos').unique().height} of {res.select('pos').unique().height} ***")
        if mim.height:
            print(mim.select("pos", "exon", "ref", "alt", "paralog_allele", "assembly",
                             "frac_import_to_locus_mass_allxa"))
print(f"\nwrote {OUT}/*.import_positions.tsv")
