"""Stitch one assembly's align-to-donor + align-to-reference + synteny partitions into
ONE transport-graph parquet, via the explicit stitch() (with conservation checks).

Usage: stitch_donor.py <assembly>
"""
import json
import os
import sys

from gossamer import io as gio, schema as S
from gossamer.stitch import stitch

ROOT = "/scratch/twlab/Juan/MoRGANA_Data/SMaHT/readflow/transport_graph"
OUT = "/scratch/twlab/Juan/GOSSAMER_Data/all_donors/stitched"
asm = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

frames = [gio.scan_graph(ROOT, assembly=asm, edge_type=et).collect() for et in S.EDGE_TYPES]
# within-assembly stitch on the shared donor layer; dedupe_edges sums any exact-identity
# repeats (same coords + block + class) rather than failing.
res = stitch(frames, dedupe_edges=True)

path = f"{OUT}/{asm}.transport_graph.parquet"
res.graph.edges.write_parquet(path)
print(f"[{asm}] wrote {path}")
print(f"[{asm}] report: {json.dumps(res.report)}")
for w in res.warnings:
    print(f"[{asm}] WARN: {w}")
