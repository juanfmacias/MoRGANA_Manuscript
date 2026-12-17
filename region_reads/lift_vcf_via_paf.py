#!/usr/bin/env python3
"""Lift GRCh38 VCF records into DONOR coordinates by walking an asm10 PAF's cs tags.

WHY NOT paftools.js liftover: the production PAF is `minimap2 -x asm10 <GRCh38> <donor>`, so
query = donor and target = GRCh38, and paftools reads its BED as QUERY coordinates. Feeding it
GRCh38 positions returns donor-looking coordinates megabases away, silently (verified 2026-09-12:
GRCh38 chr15:45,040,309 came back as 49,497,534, whose sequence is unrelated). This walks the same
alignment in the direction actually needed, target -> query, so it is the exact inverse of the
alignment production used rather than a second, independent one.

WHY EVERY COVERING BLOCK, NOT THE BEST ONE (Juan, 2026-09-12: "if there's two places it could lift
to, we treat as separate scenarios"): a duplicated locus can have more than one donor copy aligned
to the same reference span. Each is reported; none is silently preferred.

cs short form: :N identical run, *xy substitution (target x -> query y), +seq present in QUERY only,
-seq present in TARGET only.
"""
import argparse, re, subprocess, sys

CS = re.compile(r'([:*+\-])([0-9]+|[A-Za-z]+)')
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def walk_to(cs, tstart, qstart, qend, strand, want):
    """Query coordinate of target position `want` (0-based), or None if it falls in a deletion.

    Returns (qpos0, matched) where matched is True when the position sits in an aligned run.
    Query coordinates are returned in FORWARD assembly orientation.
    """
    t = tstart
    q = qstart if strand == '+' else qend      # '-' walks the query backwards
    for op, val in CS.findall(cs):
        if op == ':':
            n = int(val)
            if t <= want < t + n:
                d = want - t
                return ((q + d) if strand == '+' else (q - d - 1), True)
            t += n; q = q + n if strand == '+' else q - n
        elif op == '*':
            if t == want:
                return (q if strand == '+' else q - 1, True)
            t += 1; q = q + 1 if strand == '+' else q - 1
        elif op == '-':                        # bases in TARGET only: no query position
            n = len(val)
            if t <= want < t + n:
                return (None, False)
            t += n
        elif op == '+':                        # bases in QUERY only
            n = len(val)
            q = q + n if strand == '+' else q - n
    return (None, False)


def faidx(fa, chrom, start1, end1):
    out = subprocess.run(["samtools", "faidx", fa, f"{chrom}:{start1}-{end1}"],
                         capture_output=True, text=True)
    if out.returncode != 0:
        return None
    return "".join(out.stdout.split("\n")[1:]).upper()


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paf", required=True, help="asm10 PAF with cs tags (query=donor, target=GRCh38)")
    ap.add_argument("--vcf", required=True, help="VCF in GRCh38 coordinates")
    ap.add_argument("--donor-fa", required=True, help="donor assembly fasta (for the REF check)")
    ap.add_argument("--out", required=True, help="TSV of lifted records, one row per covering block")
    a = ap.parse_args()

    recs = []
    for line in open(a.vcf):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        recs.append({"chrom": f[0], "pos": int(f[1]), "id": f[2], "ref": f[3].upper(), "alt": f[4].upper()})
    if not recs:
        sys.exit(f"ABORT: no records in {a.vcf}")

    blocks = []
    for line in open(a.paf):
        f = line.rstrip("\n").split("\t")
        if len(f) < 12:
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
        if cs is None:
            continue
        blocks.append({"q": f[0], "qs": int(f[2]), "qe": int(f[3]), "strand": f[4],
                       "t": f[5], "ts": int(f[7]), "te": int(f[8]), "mapq": int(f[11]), "cs": cs})
    if not blocks:
        sys.exit(f"ABORT: no cs-tagged records in {a.paf} — the PAF must come from minimap2 -c --cs")

    rows = []
    for r in recs:
        cover = [b for b in blocks if b["t"] == r["chrom"] and b["ts"] <= r["pos"] - 1 < b["te"]]
        if not cover:
            rows.append((r["id"], r["pos"], r["ref"], r["alt"], "NONE", "", "", "", "no_covering_block", ""))
            continue
        for b in cover:
            qpos, ok = walk_to(b["cs"], b["ts"], b["qs"], b["qe"], b["strand"], r["pos"] - 1)
            if not ok:
                rows.append((r["id"], r["pos"], r["ref"], r["alt"], b["q"], "", b["strand"],
                             b["mapq"], "position_in_deletion", ""))
                continue
            n = len(r["ref"])
            if b["strand"] == '+':
                obs = faidx(a.donor_fa, b["q"], qpos + 1, qpos + n)
                donor_pos1 = qpos + 1
            else:
                obs = faidx(a.donor_fa, b["q"], qpos - n + 2, qpos + 1)
                obs = revcomp(obs) if obs else obs
                donor_pos1 = qpos - n + 2
            status = "REF_MATCH" if obs == r["ref"] else ("REF_MISMATCH" if obs else "faidx_failed")
            rows.append((r["id"], r["pos"], r["ref"], r["alt"], b["q"], donor_pos1, b["strand"],
                         b["mapq"], status, obs or ""))

    with open(a.out, "w") as fh:
        fh.write("id\tgrch38_pos\tref\talt\tdonor_contig\tdonor_pos\tstrand\tmapq\tstatus\tdonor_bases\n")
        for t in rows:
            fh.write("\t".join(str(x) for x in t) + "\n")

    n_match = sum(1 for t in rows if t[8] == "REF_MATCH")
    multi = {}
    for t in rows:
        multi[t[0]] = multi.get(t[0], 0) + 1
    print(f"  records {len(recs)}   lifted rows {len(rows)}   REF_MATCH {n_match}")
    for t in rows:
        print(f"    {t[0]:<20} GRCh38 {t[1]:>10}  {t[2]}>{t[3]:<20} -> {t[4]}:{t[5]} ({t[6]}) mapq {t[7]}  {t[8]}"
              + (f"  donor has '{t[9]}'" if t[8] == "REF_MISMATCH" else ""))
    dup = [k for k, v in multi.items() if v > 1]
    print(f"  records lifting to MORE THAN ONE block (separate scenarios): {len(dup)}"
          + (f" -> {', '.join(dup)}" if dup else ""))


if __name__ == "__main__":
    main()
