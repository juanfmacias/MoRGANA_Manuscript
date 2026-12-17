"""Compare a freshly computed cohort_recurrence against the one on disk, then replace it — or refuse.

Written for the 2026-09-13 recompute after Juan changed `distorted_families` to all-non-simple. A cohort roll-up is
a canonical output that gets overwritten in place, and the only thing that should change here is the DERIVED
distortion layer. Everything that describes the input — the loci, how many assemblies and donors saw each one, and
the per-motif counts — must be identical, because the motif tables did not change. A silent difference there would
mean the inputs moved under us (a missing haplotype, a re-run stage 1), not a definition change.

MUST BE IDENTICAL   contig, start, end, n_assemblies, n_donors, n_<motif> (every one) -- and the row set itself
EXPECTED TO CHANGE  every column derived from the distorted set: n_distorted, n_donors_distorted, donor_recurrence,
                    n_donors_both_haps, n_donors_hap_discordant (a donor is "hap discordant" when one haplotype is
                    distorted and the other is not, so the definition moves it -- run_s3.sbatch's header lists the
                    same five as the donor-level columns), breadth, class_concordance, dominant_motif, dominant_n,
                    dominant_recurrence, recurrence_class
CHECKED             on the new table, n_distorted == n_assemblies - n_simple (the definition Juan asked for)

Usage: cohort_compare_replace.py <old.parquet> <new.parquet> [--replace]
       without --replace it only reports; with it, the new table replaces the old (and its .tsv / .params.json)
       only if every invariant holds.
"""
import json
import os
import shutil
import sys

import polars as pl

OLD, NEW = sys.argv[1], sys.argv[2]
REPLACE = "--replace" in sys.argv
KEY = ["contig", "start"]

old = pl.read_parquet(OLD)
new = pl.read_parquet(NEW)
print(f"old {OLD}: {old.height:,} rows x {old.width} cols")
print(f"new {NEW}: {new.height:,} rows x {new.width} cols", flush=True)

fail = []
if old.height != new.height:
    fail.append(f"row count {old.height:,} -> {new.height:,}")
if set(old.columns) != set(new.columns):
    fail.append(f"columns differ: only-old {sorted(set(old.columns) - set(new.columns))}, "
                f"only-new {sorted(set(new.columns) - set(old.columns))}")

DERIVED = ("n_distorted", "n_donors_distorted", "donor_recurrence", "n_donors_both_haps",
           "n_donors_hap_discordant", "breadth", "class_concordance", "dominant_motif",
           "dominant_n", "dominant_recurrence", "recurrence_class")
motif_cols = sorted(c for c in old.columns if c.startswith("n_") and c not in ("n_assemblies", "n_donors") + DERIVED)
INVARIANT = ["contig", "start", "end", "n_assemblies", "n_donors"] + motif_cols
INVARIANT = [c for c in INVARIANT if c in old.columns and c in new.columns]
print(f"invariant columns ({len(INVARIANT)}): {', '.join(INVARIANT)}", flush=True)

if not fail:
    o = old.select(INVARIANT).sort(KEY)
    n = new.select(INVARIANT).sort(KEY)
    if not o.equals(n):
        for c in INVARIANT:                       # name the offenders rather than just failing
            if c in KEY:                          # the join keys themselves: compare the row sets, not a column
                continue
            d = (o.select(KEY + [c]).join(n.select(KEY + [c]), on=KEY, suffix="_new", how="inner")
                  .filter(pl.col(c) != pl.col(f"{c}_new")))
            if d.height:
                fail.append(f"{c}: {d.height:,} rows differ, e.g. {d.head(2).to_dicts()}")
        missing = old.join(new, on=KEY, how="anti").height + new.join(old, on=KEY, how="anti").height
        if missing:
            fail.append(f"row set differs on {missing:,} loci")
        if not fail:
            fail.append("frames differ but no invariant column does — check dtypes/column order "
                        f"(old {[str(t) for t in o.dtypes]} vs new {[str(t) for t in n.dtypes]})")

# the definition Juan asked for, asserted on the new table
if "n_simple" in new.columns:
    bad = new.filter(pl.col("n_distorted") != pl.col("n_assemblies") - pl.col("n_simple")).height
    print(f"check n_distorted == n_assemblies - n_simple on the NEW table: {'OK' if bad == 0 else str(bad) + ' ROWS FAIL'}", flush=True)
    if bad:
        fail.append(f"n_distorted != n_assemblies - n_simple on {bad:,} rows")

with pl.Config(tbl_rows=20, tbl_width_chars=160, float_precision=4):
    print("\nwhat changed (the derived layer):")
    # values are a mix of counts and means, so they are formatted as strings: one column of mixed dtype is not a
    # polars Series (the first attempt raised "unexpected value while building Series of type Int64")
    def fmt(x):
        return f"{x:,}" if isinstance(x, int) else f"{x:.4f}"

    rows = [("sum n_distorted", old["n_distorted"].sum(), new["n_distorted"].sum()),
            ("mean breadth", old["breadth"].mean(), new["breadth"].mean()),
            ("loci breadth >= 0.8", old.filter(pl.col("breadth") >= 0.8).height, new.filter(pl.col("breadth") >= 0.8).height),
            ("loci n_distorted == 0", old.filter(pl.col("n_distorted") == 0).height, new.filter(pl.col("n_distorted") == 0).height),
            ("loci n_distorted == n_assemblies", old.filter(pl.col("n_distorted") == pl.col("n_assemblies")).height,
             new.filter(pl.col("n_distorted") == pl.col("n_assemblies")).height)]
    print(pl.DataFrame({"quantity": [r[0] for r in rows],
                        "old": [fmt(r[1]) for r in rows],
                        "new": [fmt(r[2]) for r in rows]}))
    # cast before subtracting: polars `len()` is u32 and an unsigned difference WRAPS (a -35,531 delta printed as
    # 4,294,931,765 on the first run of this comparison, 2026-09-13)
    cls = (old.group_by("recurrence_class").len().rename({"len": "old"})
             .join(new.group_by("recurrence_class").len().rename({"len": "new"}), on="recurrence_class", how="full", coalesce=True)
             .with_columns(pl.col("old").fill_null(0).cast(pl.Int64), pl.col("new").fill_null(0).cast(pl.Int64))
             .with_columns((pl.col("new") - pl.col("old")).alias("delta")).sort("recurrence_class"))
    print("\nrecurrence_class:")
    print(cls)

if fail:
    print("\nREFUSED — an invariant changed, so this is not just the definition change:")
    for f in fail:
        print(f"  {f}")
    sys.exit(2)
print("\nall invariants hold: only the derived distortion layer changed.")

if REPLACE:
    base_old, base_new = OLD[:-len(".parquet")], NEW[:-len(".parquet")]
    for ext in (".parquet", ".tsv", ".params.json"):
        src, dst = base_new + ext, base_old + ext
        if os.path.exists(src):
            shutil.move(src, dst)
            print(f"replaced {dst}")
        elif os.path.exists(dst) and ext != ".parquet":
            print(f"WARNING {src} missing; {dst} left as it was and is now STALE")
    p = base_old + ".params.json"
    if os.path.exists(p):
        print("params now on disk:", json.dumps({k: v for k, v in json.load(open(p)).items() if k != "inputs"}))
else:
    print("(report only; pass --replace to overwrite the canonical table)")
