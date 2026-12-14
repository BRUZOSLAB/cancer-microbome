# ------------------------------------------------------------------------------
# compare.py
# Purpose: Compare two 09_tables folders: exact bytes for text tables, frame
#          equality for parquet.
# Inputs:  Two folders (reference, rebuilt).
# Outputs: same/DIFF per file and a final RESULT line on stdout.
# Run:     python read-level/01_data_preparation/results_merge_20261013/compare.py <results/09_tables> <rebuilt>
# ------------------------------------------------------------------------------
"""Compare rebuilt 09_tables with results/09_tables: exact bytes for text, frame equality for parquet."""
import sys, polars as pl
from pathlib import Path
old, new = Path(sys.argv[1]), Path(sys.argv[2])
bad = 0
for f in sorted(old.iterdir()):
    g = new / f.name
    if not g.exists():
        print("MISSING", f.name); bad += 1; continue
    if f.suffix == ".parquet":
        same = pl.read_parquet(f).equals(pl.read_parquet(g))
    else:
        same = f.read_bytes() == g.read_bytes()
    print("same" if same else "DIFF", f.name, flush=True); bad += not same
extra = sorted(p.name for p in new.iterdir() if not (old / p.name).exists())
print("extra in rebuilt:", extra)
print("RESULT:", "ALL IDENTICAL" if bad == 0 else f"{bad} DIFFER")
