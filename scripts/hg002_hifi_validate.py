"""Validate the HG002 HiFi 10 kb root and decide whether it can carry absolute leakage/M3.

MoRGANA asked me to confirm the root scans cleanly, since the two synteny partitions were
rebuilt separately today after a dependency race.

The real question is tol_bins. My 2026-07-22 measurement on the SMHT001 10 kb LR graph found
10 kb PATHOLOGICAL for leakage: tol=0 -> ~28% spurious intrinsic donor2donor leakage (a read
spanning a bin counted as leaked) and M3 negative; tol=1 (+/-10 kb) -> forgives real
displacement, M3 collapses to +0.002 against MoRGANA's +0.0146. That is why Juan moved the
genome-wide LR view to 100 kb.

BUT that was measured before/around the base-pair migration. Under morgana-transport-2 a read
contributes its bp to every cell its alignment crosses, so a straddling read may no longer look
leaked at tol=0. Re-test rather than assume: the diagnostic is INTRINSIC donor2donor leakage,
which should be ~0 for HiFi self-alignment. Whichever tol gives that is the right one.
Summarise POOLED (sum_num/sum_den), never the unweighted per-bin mean.
"""
import polars as pl

from gossamer import io as gio, schema as S
from gossamer.graph import TransportGraph
import gossamer.spiders as sp

import sys
ROOT = sys.argv[1] if len(sys.argv) > 1 else \
    "/scratch/twlab/Juan/HPRC_r2/MoRGANA/HG002/hifi/transport_graph_10000"
BIN = int(sys.argv[2]) if len(sys.argv) > 2 else 10000


def pooled(df):
    num = df["numerator"].drop_nulls().sum()
    den = df["denominator"].drop_nulls().sum()
    return (num / den) if den else None


for asm in ("HG002_mat", "HG002_pat"):
    print(f"\n{'='*70}\n== {asm} ==")
    raw = gio.read_graph(ROOT, assembly=asm, validate=False)
    warns = gio.validate_graph(raw)
    unit, depth = gio.infer_count_units(raw, bin_size=BIN)
    print(f"  edges={raw.height:,}  units={unit}  depth~{depth:.1f}X  warnings={len(warns)}")
    for w in warns:
        print(f"    WARN: {w}")

    # all three edge types present, and the synteny partition (rebuilt today) is sane
    per_type = raw.group_by("edge_type").agg(
        pl.len().alias("edges"), pl.col("Count").sum().alias("bp"))
    print(per_type.sort("edge_type"))
    types = set(raw["edge_type"].unique())
    missing = set(S.EDGE_TYPES) - types
    print(f"  edge types present: {sorted(types)}"
          f"{'   MISSING: ' + str(missing) if missing else '   (all 3 OK)'}")

    g = TransportGraph.from_root(ROOT, assembly=asm, bin_size=BIN)

    print("  --- tol_bins sweep: intrinsic donor2donor leakage is the diagnostic ---")
    for tol in (1, 0):
        d1 = sp.get("donor_align_source_leakage").run(g, bin_size=BIN, tol_bins=tol)
        s2 = sp.get("ref_align_source_leakage_on_donor").run(g, bin_size=BIN, tol_bins=tol)
        intr, ref = pooled(d1), pooled(s2)
        print(f"    tol={tol}:  intrinsic(donor2donor) pooled={intr:.4f}"
              f"   ref_on_donor pooled={ref:.4f}   M3 pooled={ref - intr:+.4f}")
    esc = sp.get("escape_interchrom").run(g, bin_size=BIN)
    print(f"    escape_interchrom (donor) pooled-ish mean="
          f"{esc['metric_value'].drop_nulls().mean()*100:.4f}%")

print("\nREADING: intrinsic should be ~0 for HiFi aligned back to its own assembly.")
print("If BOTH tols give a large intrinsic, 10 kb cannot carry absolute leakage/M3 and the")
print("packet must either use a 100 kb rebuild or ship with leakage-family metrics flagged.")
