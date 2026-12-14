# ------------------------------------------------------------------------------
# compare_tables.py
# Purpose: Compare regenerated cohort tables (09_tables) with the previous ones
#          after the BNg14 rename.
# Inputs:  Two folders: previous 09_tables and regenerated 09_tables.
# Outputs: Report on stdout: same/DIFF per table; changed rows of
#          sample_metadata.
# Run:     python read-level/01_data_preparation/metadata_update_20261013/compare_tables.py <old_09_tables> <new_09_tables>
# ------------------------------------------------------------------------------
"""Compare a regenerated 09_tables dir with the current one after mapping BNg14 -> ENCE16_BNg14.
Text tables: byte comparison after the token rename (row order kept by the aggregator; if that
fails, sorted-line comparison). Parquet: frame equality after sorting on key columns.
sample_metadata: which rows/columns changed."""
import re, sys, time, polars as pl
from collections import Counter
from pathlib import Path
old, new = Path(sys.argv[1]), Path(sys.argv[2])
TOK = re.compile(r"(?<![A-Za-z0-9_])BNg14(?![A-Za-z0-9])")
for f in sorted(old.iterdir()):
    t0 = time.time(); g = new / f.name
    if not g.exists():
        print(f"MISSING in new: {f.name}", flush=True); continue
    if f.name == "sample_metadata.tsv":
        a = pl.read_csv(f, separator="\t", infer_schema_length=0).with_columns(pl.col("sample_code").replace({"BNg14": "ENCE16_BNg14"}))
        b = pl.read_csv(g, separator="\t", infer_schema_length=0)
        print(f"{f.name}: cols added {[c for c in b.columns if c not in a.columns]}, removed {[c for c in a.columns if c not in b.columns]}")
        j = a.join(b, on="sample_code", suffix="_new", how="full", coalesce=True)
        ch = {r["sample_code"]: tuple(c for c in a.columns if c != "sample_code" and r.get(c) != r.get(c + "_new")) for r in j.iter_rows(named=True)}
        ch = {k: v for k, v in ch.items() if v}
        print(f"   rows changed: {len(ch)}  {Counter(ch.values())}", flush=True); continue
    if f.suffix == ".parquet":
        a, b = pl.read_parquet(f), pl.read_parquet(g)
        if f.name.startswith("sample_metadata"):
            print(f"{f.name}: metadata, see .tsv", flush=True); continue
        if "sample_code" in a.columns:
            a = a.with_columns(pl.col("sample_code").replace({"BNg14": "ENCE16_BNg14"}))
        keys = [c for c in ("sample_code", "method", "rank", "taxon_id") if c in a.columns]
        same = a.columns == b.columns and a.height == b.height and a.sort(keys).equals(b.sort(keys))
        print(f"{'same' if same else 'DIFF'} {f.name} ({a.height} rows, {time.time()-t0:.0f}s)", flush=True); continue
    ta, tb = TOK.sub("ENCE16_BNg14", f.read_text()), g.read_text()
    how = "bytes" if ta == tb else ("sorted lines" if sorted(ta.splitlines()) == sorted(tb.splitlines()) else None)
    print(f"{'same ('+how+')' if how else 'DIFF'} {f.name}", flush=True)
