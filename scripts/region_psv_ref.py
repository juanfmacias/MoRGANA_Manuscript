"""Paralogous sequence variants (PSVs) between two GRCh38 copies of a segment, from a minimap2 PAF
with long-form cs tags (copy B aligned as query to copy A as target).

Emits one row per difference, in A's GRCh38 coordinates: pos (0-based), type (snv|del|ins), A base(s),
B base(s). Only the primary alignment records (tp:A:P) are walked. minimap2 reports cs along the
target in increasing coordinate for both strands, so a minus-strand B is handled by the aligner.

With <B_chrom> <B_offset0> it also emits the site's coordinate in B (added 2026-09-13, Juan: "the specific
variant sites to look at in SORD and SORD2P"): the query pointer is tracked alongside the target pointer, and
for a MINUS-strand record the query runs backwards, so the B position of a site consuming query offset q is
`B_offset0 + qe - 1 - q` rather than `B_offset0 + qs + q`. Without them the b_* columns are empty and the
output is byte-identical to the old one apart from the two extra headers.

Usage: region_psv_ref.py <paf B->A> <A_chrom> <A_offset0> <out.tsv> [<B_chrom> <B_offset0>]
  A_offset0 / B_offset0 = 0-based GRCh38 start of the extracted A / B sequence (so positions are absolute).
"""
import re
import sys

PAF, ACHR, AOFF, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
BCHR = sys.argv[5] if len(sys.argv) > 5 else ""
BOFF = int(sys.argv[6]) if len(sys.argv) > 6 else 0
# cs short form ':N' (match run) or long form '=SEQ' (matched bases spelled out, --cs=long)
tok = re.compile(r"(:[0-9]+|=[A-Za-z]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")
rows = []
n_prim = 0
for line in open(PAF):
    f = line.rstrip("\n").split("\t")
    tags = {t[:2]: t[5:] for t in f[12:]}
    if tags.get("tp") != "P":
        continue
    n_prim += 1
    tstart = int(f[7]); pos = tstart
    qs, qe, strand = int(f[2]), int(f[3]), f[4]
    q = 0                       # query bases consumed so far, in alignment order
    cs = tags.get("cs")
    if cs is None:
        raise SystemExit("PAF has no cs tag; rerun minimap2 with --cs")

    def bpos(consumed):
        """B coordinate of the site consuming query offset `consumed` (empty if B not given)."""
        if not BCHR:
            return ""
        return BOFF + (qe - 1 - consumed if strand == "-" else qs + consumed)

    for m in tok.finditer(cs):
        t = m.group(0)
        if t[0] == ":":
            n = int(t[1:]); pos += n; q += n
        elif t[0] == "=":
            n = len(t) - 1; pos += n; q += n
        elif t[0] == "*":
            rows.append((AOFF + pos, "snv", t[1].upper(), t[2].upper(), bpos(q))); pos += 1; q += 1
        elif t[0] == "-":                      # bases present in A, absent from B: no query base consumed
            rows.append((AOFF + pos, "del", t[1:].upper(), "-", bpos(q))); pos += len(t) - 1
        elif t[0] == "+":                      # bases present in B, absent from A
            n = len(t) - 1
            b0, b1 = bpos(q), bpos(q + n - 1)
            rows.append((AOFF + pos, "ins", "-", t[1:].upper(), min(b0, b1) if BCHR else ""))
            q += n
    print(f"primary record: query {f[0]}:{f[2]}-{f[3]} ({f[4]}) -> target {f[5]}:{int(f[7]) + AOFF}-{int(f[8]) + AOFF}  "
          f"matches {f[9]}/{f[10]}  identity {int(f[9]) / int(f[10]):.4f}", flush=True)
rows.sort()
with open(OUT, "w") as fh:
    fh.write("chrom\tpos0\ttype\tA_allele\tB_allele\tb_chrom\tb_pos0\n")
    for p, ty, a, b, bp in rows:
        fh.write(f"{ACHR}\t{p}\t{ty}\t{a}\t{b}\t{BCHR}\t{bp}\n")
snv = sum(1 for r in rows if r[1] == "snv")
print(f"{n_prim} primary record(s); {len(rows)} differences: {snv} SNV, {sum(1 for r in rows if r[1]=='del')} del, "
      f"{sum(1 for r in rows if r[1]=='ins')} ins -> {OUT}")
by_bin = {}
for p, ty, a, b, _bp in rows:
    if ty == "snv":
        by_bin[p // 1000 * 1000] = by_bin.get(p // 1000 * 1000, 0) + 1
print("SNV PSVs per 1 kb bin: " + ", ".join(f"{k:,}:{v}" for k, v in sorted(by_bin.items())))
