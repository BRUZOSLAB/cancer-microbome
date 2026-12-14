#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 09_summaries.py
# Purpose: run 05_readlevel_summary, 06c_msa_summary, 08_t5_figures,
#          07_flag_atlas in order.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/06_post_analysis/C_contam_misassign/scripts/09_summaries.py
# ------------------------------------------------------------------------------
"""09_summaries.py - run 05_readlevel_summary, 06c_msa_summary, 08_t5_figures, 07_flag_atlas in order."""
import runpy, sys
from pathlib import Path
sys.dont_write_bytecode = True
H = Path(__file__).resolve().parent
for s in ["05_readlevel_summary.py", "06c_msa_summary.py", "08_t5_figures.py", "07_flag_atlas.py"]:
    print(f"===== {s}", file=sys.stderr, flush=True)
    try:
        runpy.run_path(str(H / s), run_name="__main__")
    except Exception:
        import traceback; traceback.print_exc()
