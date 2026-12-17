"""UCSC hg38 cpgIslandExt table dump -> sorted BED, WITH A COORDINATE-SPACE ASSERTION.

WHY THIS EXISTS. The previous CpG file, `cpgIslandExt.chr.sorted.bed.gz`, was in **CHM13v2
coordinates** and had been joined to GRCh38 bins for an unknown length of time. Nothing caught
it: the filename says `.chr.sorted`, which names no assembly; a checksummed rsync verified the
file had been MOVED intact but never that it was the right genome; and CpG islands at CHM13
positions still land inside GRCh38 chromosomes almost everywhere, so the join succeeded and
produced plausible numbers.

It was detectable the whole time, by one check: three chromosomes carried islands positioned
PAST THE END of the GRCh38 chromosome.

    chrom   CHM13-coord file max   GRCh38 length   over by
    chr20        66,188,411          64,444,167     +1.74 Mb
    chr22        51,297,386          50,818,468     +0.48 Mb
    chrY         62,441,895          57,227,415     +5.21 Mb

So this converter REFUSES to write unless every interval fits inside its GRCh38 contig. An
annotation file that cannot be proven to be in the target coordinate space is not usable, and
"it loaded fine" is not evidence -- a wrong-assembly BED loads perfectly.

Source: https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz
UCSC table layout (NOT bed): bin, chrom, chromStart, chromEnd, name, length, cpgNum, gcNum,
perCpg, perGc, obsExp -- hence the column pick below.

Usage: make_cpg_island_bed.py [src.txt.gz] [out.bed.gz] [hg38.fa.fai]
"""
import gzip
import subprocess
import sys

SRC = (sys.argv[1] if len(sys.argv) > 1 else
       "/ref/twlab/data/Common_References/GRCh38_Annotations/cpgIslandExt.txt.gz")
OUT = (sys.argv[2] if len(sys.argv) > 2 else
       "/scratch/twlab/Juan/GOSSAMER_Data/refs/cpgIslandExt.hg38.sorted.bed.gz")
FAI = (sys.argv[3] if len(sys.argv) > 3 else "/scratch/twlab/genome/hg38/hg38.fa.fai")

lengths = {}
with open(FAI) as fh:
    for line in fh:
        f = line.split("\t")
        lengths[f[0]] = int(f[1])

rows, skipped_contig = [], 0
violations = []
with gzip.open(SRC, "rt") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 4:
            continue
        chrom, start, end = f[1], int(f[2]), int(f[3])
        if chrom not in lengths:          # alt/random/chrUn not in the primary fai
            skipped_contig += 1
            continue
        if end > lengths[chrom]:
            violations.append((chrom, start, end, lengths[chrom]))
        rows.append((chrom, start, end))

if violations:
    print(f"COORDINATE-SPACE ASSERTION FAILED: {len(violations)} interval(s) extend past the "
          f"end of their GRCh38 contig. This file is NOT in GRCh38 coordinates.",
          file=sys.stderr)
    for c, s, e, L in violations[:10]:
        print(f"  {c}:{s}-{e}  exceeds {c} length {L} by {e - L:,}", file=sys.stderr)
    raise SystemExit(1)

rows.sort(key=lambda r: (r[0], r[1]))
tmp = OUT[:-3] if OUT.endswith(".gz") else OUT
with open(tmp, "w") as fh:
    for chrom, start, end in rows:
        fh.write(f"{chrom}\t{start}\t{end}\n")

HTSBIN = ("/ref/twlab/software/JFMV/spack/opt/spack/linux-x86_64/"
          "htslib-1.21-5mz3h5h2tdzycjxef27sipiiz6hhympo/bin")
subprocess.run([f"{HTSBIN}/bgzip", "-f", tmp], check=True)
subprocess.run([f"{HTSBIN}/tabix", "-f", "-p", "bed", OUT], check=True)

print(f"wrote {len(rows):,} CpG islands -> {OUT}")
print(f"  skipped {skipped_contig:,} record(s) on contigs absent from {FAI} "
      f"(alt/random/chrUn)")
print(f"  COORDINATE-SPACE ASSERTION PASSED: every interval fits inside its GRCh38 contig")
for c in ("chr20", "chr22", "chrY"):
    mx = max((e for ch, s, e in rows if ch == c), default=0)
    print(f"  {c} max {mx:,} <= {lengths[c]:,}")
