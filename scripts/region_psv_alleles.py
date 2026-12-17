"""One haplotype's alleles at a list of GRCh38 positions, read from MoRGANA's assembly-to-GRCh38 PAF
(long-form cs tags), plus every SNV the haplotype carries vs GRCh38 inside a window.

For each primary PAF record overlapping the window on the target chromosome, walk the cs string
along the target: ':N' = N matching bases (haplotype allele == GRCh38 base), '*ab' = substitution
(GRCh38 a, haplotype b), '-seq' = bases deleted in the haplotype, '+seq' = insertion (no target
position consumed). Positions not covered by any primary record get allele NA.

EMITS  <out>  tsv: assembly pos0 type allele ref alt  -- one row per requested position (type psv; allele = base, '-'
       for deleted, 'NA' uncovered), then rows type=snv for every substitution in the window, and (2026-09-12) rows
       type=ins / type=del for every insertion / deletion the haplotype carries vs GRCh38 in the window (pos0 = the
       target position the event sits at, the same convention as region_psv_ref.py; ref/alt hold the bases; the
       allele column holds the event length), so indel PSVs can be scored per haplotype too.

Usage: region_psv_alleles.py <paf> <assembly> <chrom> <win_lo> <win_hi> <positions.tsv (col pos0)> <out.tsv>
"""
import re
import sys

PAF, ASM, CHR, LO, HI, POS, OUT = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], sys.argv[7]
want = sorted({int(l.split("\t")[1]) for i, l in enumerate(open(POS)) if i > 0 and l.strip()})
# cs short form ':N' (MoRGANA's PAFs) or long form '=SEQ'; both mean N matching bases
tok = re.compile(r"(:[0-9]+|=[A-Za-z]+|\*[a-z][a-z]|\+[a-z]+|-[a-z]+)")
allele = {}        # pos -> base / '-'
snvs = []          # (pos, ref, alt) inside window
indels = []        # (pos, type, ref, alt) inside window: del = bases of GRCh38 absent from the haplotype at pos..; ins = bases present in the haplotype before target pos
covered = set()
n_rec = 0
for line in open(PAF):
    f = line.split("\t", 12)
    if f[5] != CHR:
        continue
    ts, te = int(f[7]), int(f[8])
    if te <= LO or ts >= HI:
        continue
    full = line.rstrip("\n").split("\t")
    tags = {t[:2]: t[5:] for t in full[12:]}
    if tags.get("tp") != "P":
        continue
    n_rec += 1
    pos = ts
    for m in tok.finditer(tags["cs"]):
        t = m.group(0)
        if t[0] in ":=":
            n = int(t[1:]) if t[0] == ":" else len(t) - 1
            if pos + n > LO and pos < HI:
                for p in want:
                    if pos <= p < pos + n:
                        allele[p] = "="          # equals GRCh38 base
                        covered.add(p)
            pos += n
        elif t[0] == "*":
            if LO <= pos < HI:
                snvs.append((pos, t[1].upper(), t[2].upper()))
                if pos in want:
                    allele[pos] = t[2].upper(); covered.add(pos)
            pos += 1
        elif t[0] == "-":
            n = len(t) - 1
            if LO <= pos < HI:
                indels.append((pos, "del", t[1:].upper(), "-"))
            for p in want:
                if pos <= p < pos + n:
                    allele[p] = "-"; covered.add(p)
            pos += n
        elif t[0] == "+":                      # insertion: target position unchanged, event recorded at pos
            if LO <= pos < HI:
                indels.append((pos, "ins", "-", t[1:].upper()))
with open(OUT, "w") as fh:
    fh.write("assembly\tpos0\ttype\tallele\tref\talt\n")
    for p in want:
        fh.write(f"{ASM}\t{p}\tpsv\t{allele.get(p, 'NA')}\t\t\n")
    for p, r, a in sorted(snvs):
        fh.write(f"{ASM}\t{p}\tsnv\t{a}\t{r}\t{a}\n")
    for p, ty, r, a in sorted(indels):
        fh.write(f"{ASM}\t{p}\t{ty}\t{len(r) if ty == 'del' else len(a)}\t{r}\t{a}\n")
print(f"[{ASM}] {n_rec} primary record(s) over {CHR}:{LO:,}-{HI:,}; {len(covered)}/{len(want)} positions covered; "
      f"{len(snvs)} SNVs, {sum(1 for x in indels if x[1] == 'ins')} ins, {sum(1 for x in indels if x[1] == 'del')} del vs GRCh38 in the window -> {OUT}")
