#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 07_prevalence_evaluate.py
# Purpose: Score each prevalence cutoff on criteria fixed before looking at
#          results.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/07_prevalence_evaluate.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/07_prevalence_evaluate.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Score each prevalence cutoff on criteria fixed before looking at results.

Input: prevalence_sensitivity/results_long.tsv from 06_prevalence_sensitivity.py.
For each design x cutoff, using the significant genera (q < 0.05) at pseudocount 0.5 (the pipeline value):
  1. pseudo_stable: also q < 0.05 with the same sign at pseudocount 0.1 AND 1.0 (same cutoff).
     A hit that depends on the value given to zeros is a zero artefact.
  2. zero_free_confirmed: on pairs where BOTH sides have reads, the majority direction matches the
     test's direction and the exact sign test gives p < 0.05 (needs >= 6 such pairs; 2/2^5 > 0.05).
  3. robust = pseudo_stable AND zero_free_confirmed.
Reported per cutoff: n_sig, n_pseudo_stable, n_zero_free_confirmed, n_robust, frac_robust,
n_sig_unstable (false-lead candidates). Also per genus: in how many cutoffs it is robust.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT  # noqa: E402

D = OUT / "prevalence_sensitivity"
L = pd.read_csv(D / "results_long.tsv", sep="\t")
L["sig"] = L.q_bh < 0.05
L["sgn"] = np.sign(L.mean_clr_diff)

key = ["design", "cutoff", "taxon_name"]
base = L[L.pseudocount == 0.5].set_index(key)
alt = {ps: L[L.pseudocount == ps].set_index(key) for ps in (0.1, 1.0)}

b = base.copy()
for ps, a in alt.items():
    a = a.reindex(b.index)
    b[f"sig_p{ps}"] = a.sig.fillna(False).astype(bool) & (a.sgn == b.sgn)
b["pseudo_stable"] = b["sig_p0.1"] & b["sig_p1.0"]
maj_ok = np.where(b.sgn > 0, b.n_both_pos_tumour_higher > b.n_both_pos / 2,
                  b.n_both_pos_tumour_higher < b.n_both_pos / 2)
b["zero_free_confirmed"] = (b.n_both_pos >= 6) & maj_ok & (b.sign_test_both_pos_p < 0.05)
b["robust"] = b.pseudo_stable & b.zero_free_confirmed
b = b.reset_index()
sig = b[b.sig]

g = sig.groupby(["design", "cutoff"])
score = pd.DataFrame({
    "genera_tested": b.groupby(["design", "cutoff"]).size(),
    "n_sig": g.size(),
    "n_pseudo_stable": g.pseudo_stable.sum(),
    "n_zero_free_confirmed": g.zero_free_confirmed.sum(),
    "n_robust": g.robust.sum(),
}).fillna(0).astype(int)
score["frac_robust"] = (score.n_robust / score.n_sig.replace(0, np.nan)).round(2)
score["n_sig_not_robust"] = score.n_sig - score.n_robust
score["robust_genera"] = sig[sig.robust].groupby(["design", "cutoff"]).apply(
    lambda x: ";".join(f"{t}({'+' if s > 0 else '-'})" for t, s in zip(x.taxon_name, x.mean_clr_diff)))
score["not_robust_genera"] = sig[~sig.robust].groupby(["design", "cutoff"]).apply(
    lambda x: ";".join(f"{t}[{'P' if not p else ''}{'Z' if not z else ''}]"
                       for t, p, z in zip(x.taxon_name, x.pseudo_stable, x.zero_free_confirmed)))
score = score.reset_index()
score.to_csv(D / "cutoff_scores.tsv", sep="\t", index=False)

per_genus = (sig.groupby(["design", "taxon_name"])
             .agg(cutoffs_sig=("cutoff", lambda c: ",".join(f"{v:g}" for v in sorted(c))),
                  n_cutoffs_sig=("cutoff", "size"), n_cutoffs_robust=("robust", "sum"),
                  direction=("sgn", lambda s: "+" if s.mean() > 0 else "-"),
                  max_zero_driven_frac=("zero_driven_frac", "max"))
             .reset_index().sort_values(["design", "n_cutoffs_robust", "n_cutoffs_sig"], ascending=[True, False, False]))
per_genus.to_csv(D / "per_genus_robustness.tsv", sep="\t", index=False)
b.to_csv(D / "results_scored.tsv", sep="\t", index=False, float_format="%.6g")

pd.set_option("display.width", 250, "display.max_colwidth", 200)
print(score.drop(columns=["robust_genera", "not_robust_genera"]).to_string(index=False))
print()
print(per_genus[per_genus.design == "all38"].to_string(index=False))
