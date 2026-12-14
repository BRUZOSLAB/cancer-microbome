#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# acinetobacter_check.py
# Purpose: same contamination tests for the reagent-list genera with marine
#          records. Native samples: rho at >= 5 reads against the low-count
#          null (as make_fig_dilution_slide.py), share of detections on the top
#          flowcell, and healthy-foot prevalence by flowcell and by country.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python acinetobacter_check.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/acinetobacter_check.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""acinetobacter_check.py - same contamination tests for the reagent-list genera with marine records.
Native samples: rho at >= 5 reads against the low-count null (as make_fig_dilution_slide.py), share of
detections on the top flowcell, and healthy-foot prevalence by flowcell and by country.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
C = HERE.parent / "C_contam_misassign"
sys.path.insert(0, str(C / "scripts"))
sys.dont_write_bytecode = True
import stats_np as S  # noqa: E402

GENERA = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter", "Vibrio", "Cutibacterium"]
B = 2000
rng = np.random.default_rng(20261031)
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
sa = pd.read_csv(C / "tables/samples_all.tsv", sep="\t")
s = sa[(sa.dna_prep == "native") & (sa.N_merged > 0)].set_index("sample_code")
N, load = s.N_merged.to_numpy(int), s.load_per_M_raw.to_numpy(float)


def rho(r):
    k = r >= 5
    return S.spearman(np.log(r[k] / N[k]), np.log(load[k]))[0], int(k.sum())


hf = sa[sa.tissue == "healthy_foot"]
for name in GENERA:
    x = g[g.taxon_name == name].set_index("sample_code")
    r = x.merged_reads.reindex(s.index).fillna(0).to_numpy(int)
    obs, n = rho(r)
    null = np.array([rho(rng.binomial(N, rng.permutation(r / N)))[0] for _ in range(B)])
    det = x.detected.reindex(hf.sample_code).fillna(False).astype(bool).to_numpy()
    d = hf.assign(det=det)
    fc = d.groupby("flowcell").det.agg(["sum", "size"]).sort_values("sum", ascending=False)
    fc = fc[fc["size"] >= 10].assign(p=lambda t: (t["sum"] / t["size"]).round(2))
    print(f"\n== {name}: rho {obs:.2f} (n={n}); null mean {null.mean():.2f}, 2.5% {np.quantile(null, .025):.2f}; beyond {obs < np.quantile(null, .025)}")
    print(f"foot det {int(d.det.sum())}/{len(d)}; top flowcell share of detections {fc['sum'].max() / d.det.sum():.2f}; "
          f"flowcells >=10 samples: {len(fc)}, with prevalence 0: {(fc.p == 0).sum()}, >= 0.8: {(fc.p >= .8).sum()}; "
          f"range {fc.p.min()}-{fc.p.max()}")
    print("by country:", d.groupby("country_name").det.mean().round(2).sort_values().to_dict())
    dd = d[d.det]
    print("median reads/sample where detected:", int(x.merged_reads.reindex(dd.sample_code).median()),
          "| median N of detected vs all foot:", int(dd.N_merged.median()), int(d.N_merged.median()))
