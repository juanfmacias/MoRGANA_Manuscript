"""Process one assembly's transport graph end to end: nine-primary + reference-specific
annotations (long parquet + donor/reference track TSVs) and the transport-motif
classification (parquet + TSV + a family-count summary). One array task per assembly.

Usage: process_donor.py <assembly> [graph_root] [bin_size] [outdir]

Defaults are the SHORT-READ graph (1 kb bins). For the HiFi long-read graph pass its
separate root and bin_size=10000 — the straddle tolerance scales off bin_size, and the
two coordinate spaces must never be mixed under one assembly= key.
"""
import os
import sys
import time

import polars as pl

from gossamer import io as gio
from gossamer.graph import TransportGraph
import gossamer.spiders as sp

asm = sys.argv[1]
ROOT = sys.argv[2] if len(sys.argv) > 2 else \
    "/scratch/twlab/Juan/MoRGANA_Data/SMaHT/readflow/transport_graph"
BIN = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
OUT = sys.argv[4] if len(sys.argv) > 4 else "/scratch/twlab/Juan/GOSSAMER_Data/all_donors"
os.makedirs(OUT, exist_ok=True)

t0 = time.time()
g = TransportGraph.from_root(ROOT, assembly=asm)
print(f"[{asm}] loaded {g.edges.height:,} edges (bin={BIN}) in {time.time()-t0:.0f}s", flush=True)

# --- stitched transport graph (the edges, for chord/circos + region queries) ---
# from_root already assembles the within-assembly graph (donor2ref + donor2donor +
# synteny sharing the donor layer); persist it so FATA has the flows, not just the
# per-node metric tracks. Matches the SR cohort's all_donors/stitched/ convention.
os.makedirs(f"{OUT}/stitched", exist_ok=True)
g.edges.write_parquet(f"{OUT}/stitched/{asm}.transport_graph.parquet")
print(f"[{asm}] wrote stitched graph ({g.edges.height:,} edges)", flush=True)

# --- annotations ---
long = pl.concat([sp.run_bundle(g, "nine_primary", bin_size=BIN),
                  sp.run_bundle(g, "reference_specific", bin_size=BIN)])
base = f"{OUT}/{asm}.annotations"
gio.write_annotations(long, base + ".parquet")
gio.write_annotation_tracks(long, base)
print(f"[{asm}] annotations: {long.height:,} rows in {time.time()-t0:.0f}s", flush=True)

# --- motifs ---
m = sp.classify_motifs(g, bin_size=BIN)
m.write_parquet(f"{OUT}/{asm}.motifs.parquet")
m.sort(["coordinate_system", "contig", "start"]).write_csv(
    f"{OUT}/{asm}.motifs.tsv", separator="\t")
summ = (m.group_by("coordinate_system", "motif_family", "motif").len()
          .with_columns(pl.lit(asm).alias("assembly"))
          .select("assembly", "coordinate_system", "motif_family", "motif", "len"))
summ.write_csv(f"{OUT}/{asm}.motif_summary.tsv", separator="\t")

print(f"[{asm}] motifs: {m.height:,} loci; DONE in {time.time()-t0:.0f}s", flush=True)
