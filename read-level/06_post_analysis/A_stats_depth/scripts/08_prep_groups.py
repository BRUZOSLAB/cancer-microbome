#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 08_prep_groups.py
# Purpose: Per-prep-group paired results for the 15 all-38 genera (Bracken
#          genus).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/08_prep_groups.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/08_prep_groups.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Per-prep-group paired results for the 15 all-38 genera (Bracken genus).

Uses the all-38 CLR matrix (same 15 genera, same CLR reference) so only the set of pairs changes.
Groups: A both native (17), B both WGA (5), C mismatched (16), C1 tumour WGA/host native (9),
C2 tumour native/host WGA (7). Exact two-sided sign-flip p per genus, BH across the 15 within group.
Exact p floor per group = 2/2^n (A 1.5e-5, B 0.0625, C 3.1e-5, C1 0.0039, C2 0.031).
Output: paired_all_tiers/prep_groups_bracken_genus.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT, bh  # noqa: E402

D = OUT / "paired_all_tiers"
clr = pd.read_csv(D / "clr_matrix_all38_bracken_genus.tsv", sep="\t").set_index("sample_code")
pairs = pd.read_csv(D / "pairs_with_caveats.tsv", sep="\t")
res = pd.read_csv(D / "paired_results_bracken_genus.tsv", sep="\t")
names = res[res.design == "all38"].set_index("taxon_id").taxon_name

taxa = [c for c in clr.columns if c != "role"]
diff = clr.loc[pairs.tumour_code, taxa].to_numpy() - clr.loc[pairs.host_code, taxa].to_numpy()


def exact_p(d):
    n = d.size
    idx = np.arange(n)
    obs = abs(d.sum())
    b = 0
    for s in range(0, 1 << n, 1 << 16):
        blk = np.arange(s, min(s + (1 << 16), 1 << n))[:, None]
        b += int(np.count_nonzero(np.abs(np.where((blk >> idx) & 1, 1.0, -1.0) @ d) >= obs - 1e-12))
    return b / (1 << n)


tp, hp = pairs.tumour_prep, pairs.host_prep
groups = {"A_both_native": (tp == "native") & (hp == "native"),
          "B_both_WGA": (tp == "wga") & (hp == "wga"),
          "C_mismatched": tp != hp,
          "C1_tumourWGA_hostNative": (tp == "wga") & (hp == "native"),
          "C2_tumourNative_hostWGA": (tp == "native") & (hp == "wga")}
rows = []
for g, m in groups.items():
    m = m.to_numpy()
    n = int(m.sum())
    part = []
    for j, t in enumerate(taxa):
        d = diff[m, j]
        part.append({"group": g, "n_pairs": n, "taxon_name": names[int(t)],
                     "n_tumour_higher": int((d > 0).sum()), "mean_clr_diff": d.mean(),
                     "p_exact": exact_p(d), "p_floor": 2 / 2 ** n})
    p = pd.DataFrame(part)
    p["q_bh_within_group"] = bh(p.p_exact)
    rows.append(p)
out = pd.concat(rows, ignore_index=True)
out.to_csv(D / "prep_groups_bracken_genus.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 200)
print(out.to_string(index=False))
