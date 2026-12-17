"""Per-interval syncmer sidecar for a transport graph: sequence content attached to the graph's NODES.

Juan, 2026-09-15: "I need a new type of parquet file for a given transport graph ... take a given interval and
attach it to the node ... encode things like k-mer (minimizer/syncmer?) spectrum per interval. To help interpreting
the transport graph info easier." Not part of the standard packet — built per graph, on demand.

WHY SYNCMERS AND NOT MINIMIZERS. A minimizer is the smallest k-mer in a WINDOW, so its selection depends on its
neighbours: one substitution can de-select k-mers that did not themselves change, and an indel shifts every window
downstream. Two diverged copies of a locus therefore select DIFFERENT positions, and the disagreement grows with
divergence — exactly the regime (SORD/SORD2P run 0.885-0.994) where the anchors matter. An open syncmer is chosen
by a property of the k-mer ALONE (its minimum s-mer sits at a fixed offset inside it), so a k-mer shared by two
sequences is selected in both, always. Density is 1/(k-s+1) and evenly spread rather than clumpy.

CANONICAL, AND WHY THAT IS NOT A DETAIL. Selection runs on the canonical (lexicographically smaller of forward and
reverse-complement) k-mer, so a locus and an inverted paralog select the SAME sites. SORD2P is on the minus strand
relative to SORD; with forward-only selection its dotplot anti-diagonal would simply not exist. `syncmer_rc` records
which strand the canonical form came from, so a renderer can tell a forward diagonal from an inverted one.

EMITS one row per (space, chrom, bin_start) — the node — with four parallel lists:
    syncmer_off    u16   offset of the k-mer's first base within the bin; ascending, so it delta-encodes
    syncmer_hash   u32   hash of the canonical k-mer. 32 bits is enough: a false dot needs a collision between two
                         specific anchors, ~2e-6 per bin pair at ~91 anchors a side, and it halves the file
    syncmer_rc     bool  the canonical form came from the reverse strand
    syncmer_mult   u16   how many times this hash occurs in THIS sequence set, saturating — lets a dotplot drop
                         high-copy anchors without a second pass, which is the difference between a plot and a
                         black square in Alu-dense windows
plus n_syncmer, n_acgt, n_N so the table explains its own density.

A dotplot between two intervals is then: join the two rows' hashes, emit (bin_A + off_A, bin_B + off_B) with
rc_A XOR rc_B giving the diagonal's direction, and filter on mult.

COORDINATE SPACES ARE NAMESPACED, same rule the graph's `edge_type` enforces: `space` is "REF" for the alignment
target and the assembly name for a donor. A donor bin and a reference bin with identical (chrom, start) are
different nodes and these rows must never be joined across the two.

Usage: interval_syncmers.py <fasta> <out.parquet> --space REF|<assembly> [--k 21] [--s 11]
                            [--bin-size 1000 [500 ...]] [--chrom chr8 ...] [--selftest]
       With several --bin-size values the sequence is scanned ONCE and one file is written per bin size, the path
       taking a .<bin>.parquet suffix; syncmer selection does not depend on the binning.
"""
import gzip
import os
import resource
import sys
import time

import numpy as np
import polars as pl

# --------------------------------------------------------------------------- args
A = sys.argv[1:]
if "--selftest" not in A and len(A) < 2:
    sys.exit(__doc__)


def opt(name, default=None, cast=str):
    return cast(A[A.index(name) + 1]) if name in A else default


def opt_list(name, cast=str):
    if name not in A:
        return []
    out, i = [], A.index(name) + 1
    while i < len(A) and not A[i].startswith("--"):
        out.append(cast(A[i])); i += 1
    return out


K = opt("--k", 21, int)
S = opt("--s", 11, int)
W = K - S + 1                      # number of s-mers in a k-mer; density is 1/W
T0 = (W - 1) // 2                  # OPEN syncmer: keep when the minimum s-mer sits in the middle. The middle is the
                                   # most mutation-robust choice -- a substitution near either end of the k-mer is
                                   # then less likely to move the minimum.
BINS = [int(b) for b in opt_list("--bin-size", int)] or [1000]
CHROMS = opt_list("--chrom")
SELFTEST = "--selftest" in A
CODE = np.full(256, 255, dtype=np.uint8)
for b, v in zip(b"ACGTacgt", [0, 1, 2, 3, 0, 1, 2, 3]):
    CODE[b] = v


def mix64(x):
    """splitmix64 finalizer — numpy uint64 multiply wraps, which is the behaviour we want."""
    x = x.astype(np.uint64, copy=True)
    x ^= x >> np.uint64(30); x *= np.uint64(0xBF58476D1CE4E5B9)
    x ^= x >> np.uint64(27); x *= np.uint64(0x94D049BB133111EB)
    x ^= x >> np.uint64(31)
    return x


def rolling_code(codes, m, dtype):
    """2-bit packed code of every length-m window, plus a validity mask (no N inside)."""
    n = codes.size - m + 1
    if n <= 0:
        return np.empty(0, dtype=dtype), np.empty(0, dtype=bool)
    acc = np.zeros(n, dtype=dtype)
    bad = np.zeros(n, dtype=bool)
    for j in range(m):
        c = codes[j:j + n]
        acc = (acc << dtype(2)) | np.where(c == 255, 0, c).astype(dtype)
        bad |= (c == 255)
    return acc, ~bad


def rc_code(codes, m, dtype):
    """2-bit code of the REVERSE COMPLEMENT of every length-m window, same indexing as rolling_code."""
    n = codes.size - m + 1
    if n <= 0:
        return np.empty(0, dtype=dtype)
    acc = np.zeros(n, dtype=dtype)
    for j in range(m):
        c = codes[m - 1 - j: m - 1 - j + n]
        comp = np.where(c == 255, 0, 3 - c).astype(dtype)
        acc = (acc << dtype(2)) | comp
    return acc


def win_argmin(h, w, n):
    """argmin over each length-w window of h, as uint8. w is 11 here, so w passes beats any clever structure."""
    best = h[0:n].copy()
    arg = np.zeros(n, dtype=np.uint8)
    for t in range(1, w):
        cand = h[t:t + n]
        better = cand < best
        best = np.where(better, cand, best)
        arg = np.where(better, np.uint8(t), arg)
    return arg


def syncmers(seq_codes):
    """(positions, canonical-hash u32, is_rc) of every open syncmer in a sequence of 2-bit codes."""
    nk = seq_codes.size - K + 1
    if nk <= 0:
        return (np.empty(0, np.int64), np.empty(0, np.uint32), np.empty(0, bool))

    # s-mer hashes, forward and reverse-complement, indexed by the s-mer's own start
    sf, ok_s = rolling_code(seq_codes, S, np.uint64)
    hf = mix64(sf); del sf
    sr = rc_code(seq_codes, S, np.uint64)
    hr = mix64(sr); del sr
    # An s-mer containing N must never win a minimum; push it to the top.
    hf[~ok_s] = np.uint64(0xFFFFFFFFFFFFFFFF)
    hr[~ok_s] = np.uint64(0xFFFFFFFFFFFFFFFF)

    kf, ok_k = rolling_code(seq_codes, K, np.uint64)
    kr = rc_code(seq_codes, K, np.uint64)
    is_rc = kr < kf
    canon = np.where(is_rc, kr, kf)
    del kf, kr

    # The s-mers of the FORWARD k-mer at i are hf[i .. i+W-1] in order. The s-mers of its reverse complement are
    # the rc s-mers in REVERSE order, hr[i+W-1] .. hr[i] -- so its argmin t maps to W-1-t on the hr window.
    arg_f = win_argmin(hf, W, nk)
    arg_r = win_argmin(hr, W, nk)
    keep = np.where(is_rc, arg_r == np.uint8(W - 1 - T0), arg_f == np.uint8(T0)) & ok_k
    del hf, hr, arg_f, arg_r

    pos = np.nonzero(keep)[0]
    return pos, (mix64(canon[pos]) >> np.uint64(32)).astype(np.uint32), is_rc[pos]


def read_fasta(path, wanted):
    op = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with op(path, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if name is not None and (not wanted or name in wanted):
                    yield name, b"".join(chunks)
                name = line[1:].split()[0].decode()
                chunks = []
            elif name is not None and (not wanted or name in wanted):
                chunks.append(line.strip())
    if name is not None and (not wanted or name in wanted):
        yield name, b"".join(chunks)


# --------------------------------------------------------------------------- selftest
if SELFTEST:
    # The property the whole design rests on: selection is a function of the k-mer alone, so a sequence and its
    # reverse complement select the SAME k-mers (as canonical hashes) at mirrored positions. A minimizer scheme
    # fails this; if it ever fails here, the dotplot anti-diagonals are wrong and nothing downstream is trustworthy.
    rng = np.random.default_rng(20260915)
    seq = rng.integers(0, 4, 200_000).astype(np.uint8)
    rc = (3 - seq)[::-1].copy()
    p1, h1, r1 = syncmers(seq)
    p2, h2, r2 = syncmers(rc)
    mirror = seq.size - K - p2[::-1]
    assert np.array_equal(np.sort(h1), np.sort(h2)), "canonical hash sets differ between a sequence and its rc"
    assert np.array_equal(p1, mirror), "syncmer positions are not mirrored under reverse complement"
    assert np.array_equal(r1, ~r2[::-1]), "rc flag does not invert under reverse complement"
    dens = p1.size / seq.size
    assert abs(dens - 1 / W) < 0.01, f"density {dens:.4f} is not ~1/{W}"
    # N handling: a k-mer spanning an N is never emitted.
    seqn = seq.copy(); seqn[100_000:100_005] = 255
    p3, _, _ = syncmers(seqn)
    assert not ((p3 >= 100_000 - K + 1) & (p3 <= 100_004)).any(), "a k-mer overlapping N was emitted"
    print(f"selftest OK  k={K} s={S} W={W} t0={T0}  density {dens:.4f} (1/W = {1/W:.4f})  "
          f"{p1.size:,} syncmers in {seq.size:,} bp; rc-symmetry, mirroring and N-masking all hold")
    sys.exit(0)

FASTA, OUT = A[0], A[1]
SPACE = opt("--space")
if not SPACE:
    sys.exit("--space is required: REF for the alignment target, or the assembly name for a donor")
print(f"host {os.uname().nodename}  {time.strftime('%F %T')}\n"
      f"fasta {FASTA}\nspace {SPACE}  k={K} s={S} W={W} t0={T0}  bins {BINS}"
      + (f"  chroms {CHROMS}" if CHROMS else ""), flush=True)

# --------------------------------------------------------------------------- pass 1: select
t0 = time.time()
chrom_names, P, H, R, LEN, NPB = [], [], [], [], [], []
for name, raw in read_fasta(FASTA, set(CHROMS)):
    codes = CODE[np.frombuffer(raw, dtype=np.uint8)]
    n_idx = np.nonzero(codes == 255)[0]
    n_n = n_idx.size
    pos, hsh, rc = syncmers(codes)
    chrom_names.append(name); P.append(pos); H.append(hsh); R.append(rc)
    LEN.append(codes.size)
    # N per BIN, not per chromosome: the counts belong to the interval the row describes. Counted off the N
    # positions rather than a full mask so the transient is the gap size, not the chromosome.
    NPB.append({B: np.bincount(n_idx // B, minlength=-(-codes.size // B)) for B in BINS})
    del n_idx
    print(f"  {name:<12} {codes.size:>12,} bp  {pos.size:>11,} syncmers  "
          f"density {pos.size / max(codes.size, 1):.4f}  N {n_n:,}  [{time.time() - t0:.0f}s]", flush=True)
    del codes
tot = sum(p.size for p in P)
print(f"pass 1: {tot:,} syncmers over {len(chrom_names)} sequences in {time.time() - t0:.0f}s", flush=True)

# --------------------------------------------------------------------------- multiplicity, over the whole set
allh = np.concatenate(H) if H else np.empty(0, np.uint32)
uniq, counts = np.unique(allh, return_counts=True)
print(f"multiplicity: {uniq.size:,} distinct hashes; "
      f"unique {int((counts == 1).sum()):,}  2-10 {int(((counts >= 2) & (counts <= 10)).sum()):,}  "
      f"11-100 {int(((counts >= 11) & (counts <= 100)).sum()):,}  >100 {int((counts > 100).sum()):,}  "
      f"max {int(counts.max()) if counts.size else 0:,}", flush=True)
counts16 = np.minimum(counts, 65535).astype(np.uint16)
del allh

# --------------------------------------------------------------------------- pass 2: attach to nodes, per bin size
for B in BINS:
    if B > 65536:
        sys.exit(f"--bin-size {B}: the offset column is u16, so a bin may not exceed 65,536 bp")
    frames = []
    for i, name in enumerate(chrom_names):
        pos, L = P[i], LEN[i]
        nb = -(-L // B)
        # EVERY bin of the grid gets a row, including bins with no syncmer at all (pure N, or the short tail bin).
        # Absent rows would make a join silently drop nodes -- on GRCh38 that is 150,313 bins of gap, 5% of the
        # genome, and a denominator computed off this file would be wrong by exactly that much.
        grid = pl.DataFrame({"chrom": pl.Series([name] * nb, dtype=pl.Utf8),
                             "bin_start": (np.arange(nb, dtype=np.int64) * B),
                             "n_N": NPB[i][B][:nb].astype(np.int64)})
        grid = grid.with_columns((pl.min_horizontal(pl.lit(B), pl.lit(L) - pl.col("bin_start")) - pl.col("n_N"))
                                 .alias("n_acgt"))
        if pos.size:
            mult = counts16[np.searchsorted(uniq, H[i])]
            df = pl.DataFrame({"chrom": pl.Series([name] * pos.size, dtype=pl.Utf8),
                               "bin_start": (pos // B * B).astype(np.int64),
                               "syncmer_off": (pos % B).astype(np.uint16),
                               "syncmer_hash": H[i],
                               "syncmer_rc": R[i],
                               "syncmer_mult": mult})
            # positions come out of np.nonzero ascending, so maintain_order keeps each list's offsets ascending
            g = (df.group_by(["chrom", "bin_start"], maintain_order=True)
                   .agg(pl.len().cast(pl.UInt32).alias("n_syncmer"), pl.col("syncmer_off"),
                        pl.col("syncmer_hash"), pl.col("syncmer_rc"), pl.col("syncmer_mult")))
            grid = grid.join(g, on=["chrom", "bin_start"], how="left")
        else:
            grid = grid.with_columns(pl.lit(None, pl.UInt32).alias("n_syncmer"),
                                     *[pl.lit(None, pl.List(t)).alias(c) for c, t in
                                       (("syncmer_off", pl.UInt16), ("syncmer_hash", pl.UInt32),
                                        ("syncmer_rc", pl.Boolean), ("syncmer_mult", pl.UInt16))])
        frames.append(grid.with_columns(
            pl.col("n_syncmer").fill_null(0),
            *[pl.col(c).fill_null(pl.lit([], dtype=pl.List(t))) for c, t in
              (("syncmer_off", pl.UInt16), ("syncmer_hash", pl.UInt32),
               ("syncmer_rc", pl.Boolean), ("syncmer_mult", pl.UInt16))]))
    out = pl.concat(frames) if frames else pl.DataFrame()
    out = (out.with_columns(pl.lit(SPACE).alias("space"), pl.lit(K).cast(pl.UInt8).alias("k"),
                            pl.lit(S).cast(pl.UInt8).alias("s"), pl.lit(B).cast(pl.Int64).alias("bin_size"))
              .select("space", "chrom", "bin_start", "bin_size", "k", "s", "n_syncmer",
                      "syncmer_off", "syncmer_hash", "syncmer_rc", "syncmer_mult", "n_acgt", "n_N"))
    path = OUT if len(BINS) == 1 else OUT.replace(".parquet", f".{B}.parquet")
    out.write_parquet(path, compression="zstd")
    print(f"-> {path}  {out.height:,} bins x {out.width} cols  {os.path.getsize(path) / 1e9:.2f} GB  "
          f"median {out['n_syncmer'].median():.0f} syncmers/bin", flush=True)

print(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB  "
      f"total {time.time() - t0:.0f}s", flush=True)
