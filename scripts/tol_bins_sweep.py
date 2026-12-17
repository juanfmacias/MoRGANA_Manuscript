"""How much of "distortion" is the straddle tolerance? One graph, several `tol_bins`.

Juan, 2026-09-17: "run bin250 at a few tol_bins values". The bin-size sweep showed the pooled metrics are
near-invariant to the grid while the per-bin distribution is not, and `tol_bins` is the obvious confound: the
acceptable window is `tol_bins x bin_size`, so refining the grid narrows the window at the same time. Holding the
GRID fixed and moving the DIAL separates the two — which the bin-size sweep on its own cannot do.

`acceptable_pairs` defines the expected destination as the synteny primary mate bin and its +-tol_bins neighbours,
and that ONE relation serves both leakage (correct outflow) and contamination (correct inflow), so both move
together with the dial. Coverage imbalance does not use it at all and is the control: it must not move.

WHAT THIS CANNOT DO. `classify_motifs` calls its spiders without `tol_bins`, so the motif LABELS are pinned at the
package default of 1 whatever this script is given. Only the metrics move here. Labelling at other tolerances needs
a pass-through in `src/gossamer/spiders/motif.py` and is a separate change.

The graph is loaded ONCE and each tolerance re-runs only the two bundles, which is the whole reason this is one job
rather than N copies of stage 1.

EMITS <out>/tol_sweep.pooled.tsv     tol x coordinate_system x metric: pooled ratio, numerator, denominator, status
      <out>/tol_sweep.quantiles.tsv  the per-bin distribution at each tolerance, zeros separated out

Usage: tol_bins_sweep.py <graph_root> <assembly> <bin_size> <out_dir> --tol 1 2 4 8
"""
import os
import resource
import sys
import time

import polars as pl

from gossamer.graph import TransportGraph
import gossamer.spiders as sp

ROOT, ASM, BIN, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4].rstrip("/")
TOLS = [int(t) for t in sys.argv[sys.argv.index("--tol") + 1:]] if "--tol" in sys.argv else [1, 2, 4, 8]
os.makedirs(OUT, exist_ok=True)
QS = [0.5, 0.9, 0.99, 0.999]

t0 = time.time()
g = TransportGraph.from_root(ROOT, assembly=ASM)
print(f"[{ASM}] loaded {g.edges.height:,} edges (bin={BIN}) in {time.time()-t0:.0f}s; tolerances {TOLS}", flush=True)

pooled, quant = [], []
for tol in TOLS:
    t1 = time.time()
    long = pl.concat([sp.run_bundle(g, "nine_primary", bin_size=BIN, tol_bins=tol),
                      sp.run_bundle(g, "reference_specific", bin_size=BIN, tol_bins=tol)])
    print(f"  tol_bins={tol} (+-{tol * BIN} bp): {long.height:,} metric rows in {time.time()-t1:.0f}s", flush=True)

    for (cs, metric), sub in long.group_by(["coordinate_system", "metric_name"]):
        ok = sub.filter(pl.col("status") == "ok")
        num, den = ok["numerator"].sum(), ok["denominator"].sum()
        pooled.append(dict(tol_bins=tol, window_bp=tol * BIN, coordinate_system=cs, metric=metric,
                           pooled=(num / den) if den else None, numerator=num, denominator=den,
                           n_bins=sub.height, n_ok=ok.height,
                           n_no_synteny=int((sub["status"] == "no_synteny").sum()),
                           n_no_synteny_source=int((sub["status"] == "no_synteny_source").sum())))
        v = ok["metric_value"].drop_nulls()
        nz = v.filter(v > 0)
        row = dict(tol_bins=tol, window_bp=tol * BIN, coordinate_system=cs, metric=metric, n=v.len(),
                   frac_zero=(v.len() - nz.len()) / v.len() if v.len() else None, mean=v.mean())
        for q in QS:
            row[f"q{q}"] = v.quantile(q)
            row[f"nz_q{q}"] = nz.quantile(q) if nz.len() else None
        quant.append(row)
    del long

pl.DataFrame(pooled).sort(["coordinate_system", "metric", "tol_bins"]).write_csv(f"{OUT}/tol_sweep.pooled.tsv", separator="\t")
pl.DataFrame(quant).sort(["coordinate_system", "metric", "tol_bins"]).write_csv(f"{OUT}/tol_sweep.quantiles.tsv", separator="\t")

with pl.Config(tbl_rows=40, tbl_width_chars=210, float_precision=5):
    print("\n=== POOLED by tolerance (reference track) ===")
    print(pl.read_csv(f"{OUT}/tol_sweep.pooled.tsv", separator="\t")
            .filter(pl.col("coordinate_system") == "reference")
            .select("metric", "tol_bins", "window_bp", "pooled", "numerator", "denominator"))
    print("\n=== DISTRIBUTION by tolerance (reference track) ===")
    print(pl.read_csv(f"{OUT}/tol_sweep.quantiles.tsv", separator="\t")
            .filter(pl.col("coordinate_system") == "reference")
            .select("metric", "tol_bins", "window_bp", "frac_zero", "nz_q0.5", "nz_q0.9", "nz_q0.99"))
print(f"\npeak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.1f} GB  total {time.time()-t0:.0f}s")
print(f"-> {OUT}/tol_sweep.{{pooled,quantiles}}.tsv")
