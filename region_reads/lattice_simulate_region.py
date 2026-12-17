#!/usr/bin/env python3
"""Deterministic paired-end LATTICE simulation — an alternative to Monte Carlo read sampling.

    lattice_simulate.py --fasta F --seq NAME --out-prefix P
                        [--read-length 150] [--stride 25]
                        [--outer-distance 356] [--stdev 88] [--n-fragment-lengths 4]

Juan's design (2026-08-03): instead of randomly sampling fragment starts, place paired-end
fragments DETERMINISTICALLY at a fixed stride across the donor sequence. Fragment starts at
0, S, 2S, 3S, ... giving a uniform sampling lattice over donor coordinate space.

WHY. The Monte Carlo arm's transport graph is an ESTIMATE: normalized edge weights never
settle (total variation decays as 1/N with no plateau out to 253X, measured on HG002 chr16).
A lattice has no sampling variance, so the graph becomes a SYSTEMATIC MEASUREMENT of the flow
field at a stated resolution rather than an estimate of it. There is also nothing to seed.

INTENDED USE (Juan): an ADDITIONAL menu item, not a replacement. Monte Carlo for modelling a
specific individual; lattice for a POPULATION ATLAS, where sampling noise must not be a
cross-individual variable and speed matters.

COVERAGE = 2L/S. At L=150, S=25 -> 12X, with every base covered by exactly 12 fragments.
Uniform, so 12X of lattice carries more usable information than 120X of random draw, which
spends most of its reads re-covering already-covered positions.

--- WHY FRAGMENT LENGTHS VARY, AND WHY THEY INTERLEAVE ------------------------------------------
A single fixed fragment length would give the aligner a DEGENERATE fragment-length distribution.
bwa/miniBWA estimate that distribution PER BATCH (`[M::mb_pestat]`) and derive proper-pair
boundaries from it, which then drive mate rescue for ambiguous pairs. With zero spread the
window collapses to a point — and the penalty lands ASYMMETRICALLY: align-to-donor pairs all
have the exact expected length, while align-to-reference pairs are shifted by real indels
between donor and reference. So the arm carrying the signal gets penalised, correlated with
the very thing being measured.

Fix (Juan): a small set of preset fragment lengths derived from the SAME distribution the Monte Carlo
arm uses, so the two menu items cannot drift apart. Defaults are the QUARTILE MIDPOINTS of
N(outer_distance, stdev) — equal-mass representatives, preserving the mean exactly:
    N(356, 88) -> 255, 328, 384, 457     mean 356, sd 74 (true sd 88)
(Quartile BOUNDARIES 297/356/415 would under-disperse badly: sd 48. Sanity check on the
theory: those boundaries are exactly what miniBWA's pestat reported on a real run, (296, 356,
415), so the model is right.)

Fragment lengths are assigned by CYCLING across consecutive fragments, and reads are written
INTERLEAVED so any aligner batch sees all of them. Batch-ordered output would reintroduce the
degeneracy per chunk — and worse, make it CHUNK-DEPENDENT, which is exactly what would break
cross-donor comparability.

--- TERMINOLOGY: "FRAGMENT LENGTH", NEVER "INSERT SIZE" (Juan, 2026-08-05) -------------------
"Insert size" is used in the field for BOTH the whole molecule between the sequencing adapters
AND the unsequenced space between the mates. Those differ by 2 x read_length = 300 bp here,
which is MORE than the entire spread of the preset distribution (255..457 spans 202 bp), and
reading one as the other flips the sign on the shortest preset. So the term is retired.

Everything here is WHOLE-MOLECULE FRAGMENT LENGTH, matching wgsim's -d / --outer-distance:
    fragment = mate1 (L) + gap + mate2 (L)
The gap is DERIVED and is allowed to be negative. At L=150 the four presets give gaps of
-45, +28, +84, +157 — so the shortest preset has its mates OVERLAPPING by 45 bp. That is a
tolerated consequence of the stated parameters, not a defect to design around: the presets are
the quartile midpoints of the SAME N(outer_distance, stdev) the Monte Carlo arm samples, and
re-deriving them on the gap would break that match, which is the thing holding the two menu
items together.

CONSEQUENCE WORTH KNOWING: a 255 bp fragment yields 255 unique bases where the others yield
300, so the presets are balanced in COUNT but not in unique bases. True unique-base coverage
is ~96% of the nominal 2L/S — "12X" at stride 25 is 11.6X in unique bases.

--- WHAT THIS DOES NOT DO -------------------------------------------------------------------
No error model (error-free, like the wgsim arm). No mutation/indel injection. Read names carry
wgsim-format origin so `morgana read-flow` parses them unchanged, with no code change.

--- KNOWN OPEN QUESTIONS (do not treat as settled) ------------------------------------------
* ALIASING. A regular lattice can land in a systematic phase relationship with periodic
  genomic structure (alpha satellite ~171 bp, other satellites their own). Random sampling is
  immune to this; a lattice is not. Varying fragment lengths means fragment ENDS are not on a
  single lattice even though starts are, which mitigates but does not remove it. TEST by
  running co-prime strides and checking whether per-bin results move.
* ANCHORING. Fragments start at donor coordinate 0. Donors differ in what sits at the start of
  each sequence, so the lattice PHASE relative to homologous sequence differs between donors.
  Per-bin fragment counts are identical regardless, so this should wash out — unverified.
(The mate-overlap question is RULED, not open — see the terminology note above.)
"""
import argparse
import sys

import numpy as np

COMP = np.zeros(256, dtype=np.uint8)
for a, b in zip(b"ACGTNacgtn", b"TGCANtgcan"):
    COMP[a] = b
COMP[COMP == 0] = ord("N")


def quartile_midpoint_fragment_lengths(mean, sd, n):
    """Equal-mass representatives of N(mean, sd): the (2i+1)/2n quantiles.

    Midpoints rather than boundaries — boundaries are the EDGES of each bin, so the tails go
    unrepresented and the spread comes out far too small (sd 48 vs a true 88 at n=4).
    """
    from math import erf, sqrt

    def z(p):                                  # inverse normal CDF by bisection; n is tiny
        lo, hi = -6.0, 6.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if 0.5 * (1 + erf(mid / sqrt(2))) < p:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    return [int(round(mean + z((2 * i + 1) / (2 * n)) * sd)) for i in range(n)]


def _splitmix64(x):
    """Stateless 64-bit hash. Vectorised, no RNG state, so a fragment's value depends only on
    its index — which is what makes the assignment identical across donors and across chunk
    boundaries."""
    z = (x.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15))
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


_PERM_CACHE = {}


def _perm_table(k):
    """All k! permutations of range(k), as an array. k is 4 by default and never large."""
    if k not in _PERM_CACHE:
        if k > 8:
            raise SystemExit(f"ABORT: {k} fragment-length presets is more than this "
                             f"permutation scheme supports (max 8)")
        from itertools import permutations
        _PERM_CACHE[k] = np.array(list(permutations(range(k))), dtype=np.int64)
    return _PERM_CACHE[k]


def block_permuted_slots(frag_idx, k, seed):
    """Which preset each fragment gets: permute all k WITHIN each block of k consecutive ones.

    NOT `i % k`. Cycling makes the fragment length a PERIODIC function of position with period
    k*S — 160 bp at stride 40 with 4 presets. That is a second periodic structure laid over the
    position lattice, introduced by us, with no reason to want it, and it can alias against
    periodic genomic sequence (alpha satellite ~171 bp and others).

    NOT free random draws either. Those destroy the coverage guarantee: a base is covered by
    2L/S fragments, and with independent draws the chance it sees all k presets is only ~87%
    at stride 25, ~58% at stride 40, and zero at stride 80. Restoring it needs more depth AND
    makes the guarantee probabilistic — back to 1/sqrt(n), the very property the lattice exists
    to escape.

    Block permutation gives both: every block of k holds each preset EXACTLY once, so balance
    is exact rather than expected, and the sequence is no longer periodic in k*S. Any 2k-1
    consecutive fragments span a complete block, so any base covered by >=2k-1 fragments still
    sees every preset — which is where the stride<=42 ceiling at L=150, k=4 comes from.

    Depends ONLY on (block index, seed), so it is identical across donors and unaffected by
    where the output chunking happens to fall.
    """
    b = frag_idx // k
    j = frag_idx % k
    table = _perm_table(k)
    pid = _splitmix64(b ^ np.uint64(seed)) % np.uint64(len(table))
    return table[pid.astype(np.int64), j]


def phase_offsets(seed, stride, replicates):
    """The R phase offsets for a randomly shifted lattice rule. THE atlas-defining draw.

    A single-phase lattice has ZERO variance and therefore looks perfectly precise while
    carrying a bias nothing inside the run can measure — precision is not accuracy. Averaging
    over R random shifts makes the estimator UNBIASED and turns the spread across replicates
    into a real error bar. This is the production method, not a diagnostic.

    THREE RULES, each with a failure it prevents:

    RANGE IS EXACTLY {0..stride-1}. Offsets are distinct only modulo the stride — a lattice at
    offset stride+3 is the same point set as one at offset 3. Anything outside that range is an
    alias, not a new phase.

    NEVER EVENLY SPACED. R evenly-spaced offsets of stride S reproduce EXACTLY the stride-S/R
    lattice: {0,10,20,30} at stride 40 is the stride-10 grid, point for point. That spends R
    times the reads on a finer DETERMINISTIC lattice with ZERO error bars — the one choice that
    defeats the entire purpose. So the offsets are drawn, never laid out.

    STRATIFIED, NOT A FREE DRAW (Juan's ruling 2026-08-05). Split {0..stride-1} into R
    contiguous strata and take one offset uniformly from each, rather than pulling R numbers
    from one hat. Three schemes, and only this one has both properties:

        evenly spaced   spread, NO randomness   -> deterministic; it IS the stride-S/R
                                                   lattice, so no error bars. Rejected.
        free draw       randomness, NO spread   -> can clump. Measured for R=8 from S=40, the
                                                   largest UNSAMPLED cyclic gap ran 9 to 16
                                                   depending on seed; at 16 that is 40% of the
                                                   phase space missed in one contiguous block.
        STRATIFIED      randomness AND spread   -> each pick is genuinely random within its
                                                   stratum, so unbiasedness and the variance
                                                   estimate both survive, but the largest gap
                                                   is bounded by 2*ceil(S/R).

    The point of R phases is to AVERAGE OVER PHASE so that whatever bias one grid alignment
    introduces cancels. Sampling only 60% of the phases averages over only 60% of them — still
    formally unbiased across all possible seeds, but a worse sample for the ONE seed actually
    shipped. Stratification costs nothing: same runs, same reads.

    Duplicates are impossible by construction, since the strata are disjoint.

    Derived from ONE seed and depending only on (seed, stride, R) — so every donor in an atlas
    gets the SAME offsets. Residual phase bias is then common to all donors and cancels in
    donor-to-donor comparison, which is what an atlas is for. Per-donor offsets would confound
    phase with biology, the exact failure the lattice exists to avoid.
    """
    if not 1 <= replicates <= stride:
        raise ValueError(f"replicates must be in 1..stride ({stride}), got {replicates}")
    # STRATIFIED: split {0..stride-1} into R contiguous strata and draw ONE offset uniformly
    # from each. Boundaries are placed by exact rational arithmetic so the strata differ in
    # width by at most one when R does not divide S, and none is ever empty.
    out = []
    for i in range(replicates):
        lo = (i * stride) // replicates
        hi = ((i + 1) * stride) // replicates
        h = int(_splitmix64(np.array([i], dtype=np.uint64) ^ np.uint64(seed))[0])
        out.append(lo + h % (hi - lo))
    return sorted(out)


def grid_starts(n_bp, span, stride, offset):
    """Fragment starts: offset, offset+S, offset+2S, ... while start+span <= n_bp.

    THE PHASE KNOB. `offset` exists for the aliasing test: a regular lattice can land in a
    systematic phase relationship with periodic genomic structure (alpha satellite ~171 bp,
    and other satellites with their own periods), which random sampling is immune to and a
    lattice is not. Running the SAME stride at several offsets and comparing the graphs
    measures that directly — if the graph moves, the lattice is phase-sensitive and the
    stride is reading structure rather than resolving it.

    Two properties worth knowing, both asserted in the self-test (`--self-test`):

    COUNT is closed-form, n = floor((n_bp - span - offset) / stride) + 1. Verified against
    the real run: chr16 at stride 30 emitted 3,013,266 = (90,398,409 - 457)/30 + 1 exactly.

    A COMPLETE SET OF OFFSETS IS JUST A FINER GRID. Stride 100 at offsets {0,25,50,75} is
    EXACTLY the stride-25 grid — so multi-offset tiling buys staging and phase diagnostics,
    never a cheaper final graph. Anyone proposing offsets as an optimisation has this
    backwards; the alignment count is identical.

    `span` is max(fragment lengths), not the per-fragment length: every start must be valid
    for EVERY preset, or which fragments exist near the sequence end would depend on where the
    cycle happened to land — making the lattice a function of how many presets there are.
    It is not.
    """
    if stride <= 0:
        raise ValueError(f"stride must be positive, got {stride}")
    if not 0 <= offset < stride:
        raise ValueError(f"offset must satisfy 0 <= offset < stride, got {offset} with S={stride}")
    max_start = n_bp - span
    if max_start < offset:
        return np.empty(0, dtype=np.int64)
    n = (max_start - offset) // stride + 1
    return offset + np.arange(n, dtype=np.int64) * stride


def self_test():
    """Grid invariants. Run with --self-test; no I/O, no aligner, seconds."""
    rng = np.random.default_rng(0)
    for _ in range(300):
        n_bp = int(rng.integers(100, 5000))
        span = int(rng.integers(10, 400))
        S = int(rng.integers(1, 60))
        o = int(rng.integers(0, S))
        g = grid_starts(n_bp, span, S, o)
        brute = np.array([p for p in range(o, n_bp - span + 1, S)], dtype=np.int64)
        assert np.array_equal(g, brute), f"count/enumeration mismatch n={n_bp} span={span} S={S} o={o}"
        if g.size:
            assert g[0] == o and g[-1] + span <= n_bp
            assert g[-1] + S + span > n_bp, "an on-grid start was dropped"

    # the offset-union identity: a complete set of evenly spaced offsets IS a finer grid
    for n_bp, span in ((10_000, 402), (7_777, 255)):
        union = np.unique(np.concatenate(
            [grid_starts(n_bp, span, 100, o) for o in (0, 25, 50, 75)]))
        assert np.array_equal(union, grid_starts(n_bp, span, 25, 0)), "offset union != finer grid"

    # nesting holds only when the fine stride DIVIDES the coarse one. 10 does not divide 25,
    # so stride-25 is NOT contained in stride-10 — the sweep ladder is two nested chains
    # (200|100|50|25 and 10|5) joined by a step that is not a refinement.
    fine5 = set(grid_starts(10_000, 402, 5, 0).tolist())
    for coarse in (10, 25, 50, 100, 200):
        assert set(grid_starts(10_000, 402, coarse, 0).tolist()) <= fine5, f"{coarse} not in 5"
    assert not set(grid_starts(10_000, 402, 25, 0).tolist()) <= \
               set(grid_starts(10_000, 402, 10, 0).tolist()), "25 must NOT nest in 10"

    # --- block-permuted fragment lengths: the three properties the SOP claims -------------
    for k in (2, 4, 8):
        idx = np.arange(0, 4000, dtype=np.uint64)
        slots = block_permuted_slots(idx, k, 0)
        # 1. EXACT BALANCE — every block of k holds each preset exactly once. This is the
        #    property free randomisation would lose, and it is what the coverage guarantee
        #    rests on.
        blocks = slots.reshape(-1, k)
        for row in blocks:
            assert sorted(row.tolist()) == list(range(k)), (k, row)
        # 2. NOT PERIODIC in k. Cycling would give slots[i] == slots[i+k] for every i; that is
        #    exactly the k*S periodicity being removed.
        assert not np.array_equal(slots[:-k], slots[k:]), f"k={k}: still periodic"
        # 3. PURE — depends only on (index, seed), so two donors get identical assignments and
        #    a chunk boundary cannot change anything.
        assert np.array_equal(block_permuted_slots(idx, k, 0), slots)
        assert np.array_equal(block_permuted_slots(idx[1234:2345], k, 0), slots[1234:2345]), \
            f"k={k}: assignment depends on where the chunk starts"
        # a different seed must actually give a different assignment
        assert not np.array_equal(block_permuted_slots(idx, k, 99), slots), f"k={k}: seed inert"

    # --- phase offsets: the rules the atlas depends on ------------------------------------
    for S, R in ((40, 8), (25, 4), (40, 40)):
        off = phase_offsets(0, S, R)
        assert len(off) == R and len(set(off)) == R, (S, R, off)      # distinct
        assert all(0 <= o < S for o in off), (S, R, off)              # in range
        assert phase_offsets(0, S, R) == off                          # pure -> same per donor
        # Even spacing is only a defect when R < S. At R == S the space is exhausted, which
        # IS the stride-1 lattice and is correct — there is no randomness left to lose.
        if 2 < R < S:
            gaps = {off[i + 1] - off[i] for i in range(len(off) - 1)}
            assert len(gaps) > 1, f"S={S} R={R}: offsets are EVENLY SPACED, which is just a " \
                                  f"finer lattice with no error bars"
    assert phase_offsets(1, 40, 8) != phase_offsets(0, 40, 8), "phase seed is inert"
    assert phase_offsets(0, 40, 40) == list(range(40)), "R=S must exhaust the space"

    # STRATIFICATION: the largest UNSAMPLED cyclic gap must be bounded, for EVERY seed --
    # that is the whole reason for stratifying, and a free draw does not give it.
    for S, R in ((40, 8), (25, 4), (40, 5), (37, 6), (100, 8)):
        bound = 2 * -(-S // R)                       # 2 * ceil(S/R)
        for sd in range(60):
            off = phase_offsets(sd, S, R)
            assert len(set(off)) == R, (S, R, sd, off)     # strata are disjoint
            g = [off[i + 1] - off[i] for i in range(R - 1)] + [off[0] + S - off[-1]]
            assert max(g) <= bound, \
                f"S={S} R={R} seed={sd}: largest gap {max(g)} exceeds the {bound} bound"
        # and every stratum is represented exactly once
        off = phase_offsets(0, S, R)
        for i, o in enumerate(off):
            assert (i * S) // R <= o < ((i + 1) * S) // R, (S, R, i, o)

    # reverse complement, on a known non-palindrome
    s = np.frombuffer(b"AACCGGTTN", dtype=np.uint8)
    assert COMP[s][::-1].tobytes() == b"NAACCGGTT"

    # equal-mass fragment lengths preserve the mean and under-disperse in a known direction
    ins = quartile_midpoint_fragment_lengths(356, 88, 4)
    assert ins == [255, 328, 384, 457], ins
    assert abs(sum(ins) / 4 - 356) < 1.0
    print("self-test: all grid invariants hold", file=sys.stderr)


# Set once in main() before any worker forks; read-only thereafter. A module global rather than
# a closure because fork-based workers inherit it for free, so the chromosome is never pickled.
_CTX = {}


def _build_block(bounds):
    """Bytes for one block of fragments: (R1_bytes, R2_bytes, n_kept).

    Pure function of `bounds` and _CTX. Called identically in the serial and parallel paths, so
    there is exactly ONE implementation of the record format and the two paths cannot drift.
    """
    lo, hi = bounds
    c = _CTX
    L, idx_L, qual = c["L"], c["idx_L"], c["qual"]
    blk = c["starts"][lo:hi]
    # BLOCK-PERMUTED, not cycled — see block_permuted_slots. Every block of k consecutive
    # fragments carries each preset exactly once, so a base's ~2L/S covering fragments still
    # span every preset, but the assignment is not periodic in k*S. Interleaving falls out of it
    # either way: consecutive output records carry different lengths, so any aligner batch sees
    # the full distribution without a separate shuffle.
    slots = block_permuted_slots(np.arange(lo, hi, dtype=np.uint64),
                                 len(c["fragments"]), c["length_seed"])
    flen = np.asarray(c["fragments"], dtype=np.int64)[slots]

    seq = c["seq"]
    m1 = seq[blk[:, None] + idx_L]                       # (n, L)
    m2 = seq[(blk + flen - L)[:, None] + idx_L]
    m2 = COMP[m2][:, ::-1]                               # reverse complement

    n_frac = ((m1 == ord("N")).sum(1) + (m2 == ord("N")).sum(1)) / (2.0 * L)
    ok = n_frac <= c["max_n_frac"]

    name = c["seq_name"]
    o1, o2 = [], []
    for j in np.nonzero(ok)[0]:
        s0 = int(blk[j])
        # wgsim-format name: <chrom>_<start>_<end>_<e1>_<e2>_<pair>, 1-BASED, so morgana
        # read-flow's origin parser reads it with NO code change. It takes the midpoint of
        # start/end as the origin, i.e. the fragment centre.
        nm = f"{name}_{s0+1}_{s0+int(flen[j])}_0:0:0_0:0:0_{lo+int(j)}".encode()
        o1.append(b"@" + nm + b"/1\n" + m1[j].tobytes() + b"\n+\n" + qual + b"\n")
        o2.append(b"@" + nm + b"/2\n" + m2[j].tobytes() + b"\n+\n" + qual + b"\n")
    return b"".join(o1), b"".join(o2), len(o1)


def load_sequence(fasta, name):
    """One sequence as a uint8 array, via the .fai so we do not read the whole file."""
    import subprocess
    out = subprocess.run(["samtools", "faidx", fasta, name],
                         capture_output=True, check=True).stdout
    lines = out.split(b"\n")
    if not lines or not lines[0].startswith(b">"):
        raise SystemExit(f"ABORT: samtools faidx returned no sequence for '{name}'")
    return np.frombuffer(b"".join(lines[1:]), dtype=np.uint8)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--draw-offsets", nargs=3, metavar=("SEED", "STRIDE", "R"), default=None,
                    help="print the R phase offsets for a randomly shifted lattice rule and "
                         "exit. ONE source of truth, so drivers and docs cannot drift.")
    ap.add_argument("--self-test", action="store_true",
                    help="check grid invariants and exit; no I/O")
    ap.add_argument("--fasta")
    ap.add_argument("--seq", help="sequence name to tile")
    ap.add_argument("--out-prefix", help="writes <prefix>_R1.fq / _R2.fq")
    ap.add_argument("--length-seed", type=int, default=0,
                    help="seed for the within-block fragment-length permutation. MUST be "
                         "identical across every donor in an atlas, or the assignment differs "
                         "between donors and confounds phase with biology. [0]")
    ap.add_argument("--offset", type=int, default=0,
                    help="lattice PHASE: starts at offset, offset+S, ... Must be 0 <= o < S. "
                         "For the aliasing test — same stride, different phase. [0]")
    ap.add_argument("--read-length", type=int, default=150)
    ap.add_argument("--stride", type=int, default=25,
                    help="fragment start spacing. coverage = 2*read_length/stride [25 -> 12X]")
    ap.add_argument("--outer-distance", type=int, default=356,
                    help="mean fragment length; presets are derived from this [356]")
    ap.add_argument("--stdev", type=int, default=88, help="fragment length sd [88]")
    # FRAGMENT LENGTH, never "insert size" (Juan's ruling 2026-08-05). "Insert" is used in
    # the field for BOTH the whole molecule between the adapters AND the unsequenced space
    # between the mates, and those differ by 2 x read_length = 300 bp here — more than the
    # entire spread of the preset distribution, and it flips the sign on the shortest preset.
    # These are WHOLE MOLECULE lengths, matching wgsim's -d / --outer-distance.
    ap.add_argument("--n-fragment-lengths", "--n-inserts", type=int, default=4,
                    dest="n_fragment_lengths",
                    help="number of preset FRAGMENT LENGTHS, as quartile midpoints [4]")
    ap.add_argument("--fragment-lengths", "--inserts", default=None,
                    dest="fragment_lengths",
                    help="comma-separated explicit fragment lengths, overriding the derivation")
    ap.add_argument("--block", type=int, default=500_000,
                    help="fragments per output block; bounds peak memory [500000]")
    ap.add_argument("--threads", type=int, default=1,
                    help="build blocks in parallel. Output is BYTE-IDENTICAL at any value "
                         "(blocks are written in order), so this is a pure speed knob and "
                         "never changes the reads [1]")
    ap.add_argument("--regions", default=None,
                    help="TSV chrom<TAB>start<TAB>end (0-based half-open); only rows whose chrom "
                         "matches --seq apply. Emit ONLY the fragments overlapping these donor "
                         "intervals, with fragment INDICES UNCHANGED, so the output is a "
                         "byte-identical SUBSET of the full-sequence run.")
    ap.add_argument("--max-n-frac", type=float, default=0.1,
                    help="drop fragments whose mates are >this fraction N [0.1]")
    a = ap.parse_args()

    if a.draw_offsets:
        sd, st, r = (int(x) for x in a.draw_offsets)
        print(" ".join(str(o) for o in phase_offsets(sd, st, r)))
        return
    if a.self_test:
        self_test()
        return
    for req in ("fasta", "seq", "out_prefix"):
        if getattr(a, req) is None:
            raise SystemExit(f"ABORT: --{req.replace('_', '-')} is required")

    L, S = a.read_length, a.stride
    fragments = ([int(x) for x in a.fragment_lengths.split(",")] if a.fragment_lengths
                 else quartile_midpoint_fragment_lengths(a.outer_distance, a.stdev,
                                                         a.n_fragment_lengths))
    if min(fragments) < L:
        raise SystemExit(f"ABORT: fragment length {min(fragments)} < read length {L} — "
                         f"mate 2 would start before the fragment begins")

    seq = load_sequence(a.fasta, a.seq)
    n_bp = seq.size
    max_frag = max(fragments)
    starts = grid_starts(n_bp, max_frag, S, a.offset)
    n_frag = starts.size

    print(f"sequence   {a.seq}  {n_bp:,} bp", file=sys.stderr)
    print(f"lattice    stride {S}, offset {a.offset}, read length {L}", file=sys.stderr)
    print(f"fragments  {fragments}   (lengths, from N({a.outer_distance}, {a.stdev}), block-permuted)",
          file=sys.stderr)
    print(f"fragments  {n_frag:,}   coverage {2*L/S:.1f}X (base basis)", file=sys.stderr)

    _CTX.update(seq=seq, starts=starts, fragments=fragments, L=L, seq_name=a.seq,
                length_seed=a.length_seed, max_n_frac=a.max_n_frac,
                idx_L=np.arange(L, dtype=np.int64), qual=b"I" * L)
    # REGION RESTRICTION. `starts` and the fragment index are computed over the WHOLE sequence
    # exactly as in a full run; only which index ranges get emitted changes. _build_block derives
    # the length preset from the absolute index (block_permuted_slots) and writes that index into
    # the read name, so the emitted records are byte-identical to the full run's. Tiling an
    # EXTRACTED subsequence instead would restart starts at 0 and renumber every fragment —
    # plausible-looking reads that are not the production reads.
    n_sel = n_frag
    if a.regions:
        iv = []
        for line in open(a.regions):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split()
            if f[0] == a.seq:
                iv.append((int(f[1]), int(f[2])))
        if not iv:
            raise SystemExit(f"ABORT: no interval in {a.regions} names sequence '{a.seq}'")
        rngs = []
        for rs, re_ in sorted(iv):
            # fragment k spans [starts[k], starts[k] + max_frag); it overlaps [rs, re_) iff
            # starts[k] < re_ and starts[k] + max_frag > rs
            lo = int(np.searchsorted(starts, rs - max_frag + 1, side="left"))
            hi = int(np.searchsorted(starts, re_ - 1, side="right"))
            if hi > lo:
                rngs.append((lo, hi))
        if not rngs:
            raise SystemExit(f"ABORT: no fragment of '{a.seq}' overlaps the given intervals")
        merged = []
        for lo, hi in sorted(rngs):
            if merged and lo <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], hi)
            else:
                merged.append([lo, hi])
        bounds = [(b, min(b + a.block, hi)) for lo, hi in merged for b in range(lo, hi, a.block)]
        n_sel = sum(hi - lo for lo, hi in merged)
        print(f"region     {len(iv)} interval(s) -> {len(merged)} index range(s), "
              f"{n_sel:,} of {n_frag:,} fragments", file=sys.stderr)
    else:
        bounds = [(lo, min(lo + a.block, n_frag)) for lo in range(0, n_frag, a.block)]
    kept = 0

    # PARALLEL OVER BLOCKS, WRITTEN STRICTLY IN ORDER.
    # A block's bytes depend only on (lo, hi) and immutable inputs — block_permuted_slots is
    # seeded by the ABSOLUTE fragment index, not by position in the loop — so blocks are
    # independent by construction. This mirrors run_wgsim_chunked in the morgana package
    # (parallel workers, then merge) with ONE added constraint: that function notes "chunk order
    # is irrelevant", which is true for Monte Carlo and FALSE here. FASTQ order sets minibwa's
    # per-batch fragment-length estimate, which drives mate rescue and is therefore part of `a`.
    # So: imap, never imap_unordered. Output is byte-identical at any thread count.
    # fork shares the sequence array copy-on-write; workers do not each copy the chromosome.
    if a.threads > 1 and len(bounds) > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(min(a.threads, len(bounds))) as pool, \
                open(f"{a.out_prefix}_R1.fq", "wb") as f1, \
                open(f"{a.out_prefix}_R2.fq", "wb") as f2:
            for b1, b2, n in pool.imap(_build_block, bounds):
                f1.write(b1); f2.write(b2); kept += n
    else:
        with open(f"{a.out_prefix}_R1.fq", "wb") as f1, open(f"{a.out_prefix}_R2.fq", "wb") as f2:
            for bd in bounds:
                b1, b2, n = _build_block(bd)
                f1.write(b1); f2.write(b2); kept += n

    dropped = n_sel - kept
    print(f"written    {kept:,} pairs" + (f"   ({dropped:,} dropped, >{a.max_n_frac:.0%} N)"
                                          if dropped else "")
          + (f"   [{a.threads} threads]" if a.threads > 1 else ""), file=sys.stderr)


if __name__ == "__main__":
    main()
