#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06_prevalence_sensitivity.py
# Purpose: Prevalence-cutoff sensitivity for the paired tumour-vs-host test
#          (Bracken genus).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/06_prevalence_sensitivity.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/06_prevalence_sensitivity.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Prevalence-cutoff sensitivity for the paired tumour-vs-host test (Bracken genus).

Same pipeline as 03_paired.py (pseudocount 0.5, CLR over the kept taxa, sign-flip test, BH across
taxa), with MINPREV (and the zero pseudocount: 0.1, 0.5, 1) varied. The cutoff changes two things at once: which genera are tested and
the CLR reference (geometric mean over kept genera), so results for the same genus can move.

Per genus it also records zero structure, because low-prevalence genera are mostly zeros:
  n_tumour0_hostpos / n_tumourpos_host0: pairs where one side is zero and the other is not
  n_both_pos: pairs with reads on both sides
  sign_test_both_pos_p: exact two-sided sign test on the pairs where both sides are non-zero
                        (does the direction hold without any zero/pseudocount pair?)
Outputs: OUT/prevalence_sensitivity/{results_long,summary,original7_across_cutoffs}.tsv
"""
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, OUT, bh  # noqa: E402

OUTD = OUT / "prevalence_sensitivity"
OUTD.mkdir(exist_ok=True)
CHUNK = 1 << 16
PSEUDOS, EXACT_MAX_N, N_PERM, SEED = [0.1, 0.5, 1.0], 20, 200_000, 11
CUTOFFS = [0.05, 0.10, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.75]
ORIGINAL7 = ["Psychrobacter", "Acinetobacter", "Stenotrophomonas", "Staphylococcus",
             "Cutibacterium", "Corynebacterium", "Streptococcus"]

pairs_all = pd.read_csv(ROOT / "results" / "10_pairs" / "pairs.tsv", sep="\t")
counts = pd.read_parquet(ROOT / "results" / "09_tables" / "counts_long.parquet")
counts = counts[(~counts.is_host_artifact) & (counts.method == "bracken") & (counts["rank"] == "genus")]
names = counts.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name


def exact_sign_flip_p(d):
    d = np.asarray(d, np.float64)
    n = d.size
    total = 1 << n
    obs = float(abs(d.sum()))
    idx = np.arange(n)
    b = 0
    for start in range(0, total, CHUNK):
        block = np.arange(start, min(start + CHUNK, total), dtype=np.int64)[:, None]
        signs = np.where((block >> idx) & 1, 1.0, -1.0)
        b += int(np.count_nonzero(np.abs(signs @ d) >= obs - 1e-12))
    return b / total


def mc_sign_flip(d, n_perm, rng):
    d = np.asarray(d, np.float64)
    obs = abs(d.sum())
    b = drawn = 0
    while drawn < n_perm:
        take = min(CHUNK, n_perm - drawn)
        signs = rng.choice((-1.0, 1.0), size=(take, d.size))
        b += int(np.count_nonzero(np.abs(signs @ d) >= obs - 1e-12))
        drawn += take
    return (b + 1) / (n_perm + 1)


def sign_test_p(k, n):
    if n == 0:
        return np.nan
    lo = min(k, n - k)
    return min(1.0, 2 * sum(comb(n, i) for i in range(lo + 1)) / 2 ** n)


def build(pairs):
    used = list(pairs.tumour_code) + list(pairs.host_code)
    return (counts[counts.sample_code.isin(used)].groupby(["sample_code", "taxon_id"]).reads.sum()
            .unstack(fill_value=0).reindex(used).fillna(0))


designs = [("all38", pairs_all), ("tiers123_n22", pairs_all[pairs_all.tier <= 3]),
           ("tiers12_n17", pairs_all[pairs_all.tier <= 2])]

rows, summ = [], []
for label, pp in designs:
    pp = pp.reset_index(drop=True)
    n = len(pp)
    w = build(pp)
    mat = w.to_numpy(np.float64)
    prev = (mat > 0).mean(axis=0)
    for PSEUDO, cut in [(ps, c) for ps in PSEUDOS for c in CUTOFFS]:
        keep = prev >= cut
        ids = list(w.columns[keep])
        sub = mat[:, keep]
        x = np.log(sub + PSEUDO)
        clr = x - x.mean(axis=1, keepdims=True)
        D = clr[:n] - clr[n:]
        T, H = sub[:n], sub[n:]
        rng = np.random.default_rng(SEED)
        res = []
        for j, tid in enumerate(ids):
            d = D[:, j]
            if np.allclose(d, 0):
                p = 1.0
            elif n <= EXACT_MAX_N:
                p = exact_sign_flip_p(d)
            else:
                p = mc_sign_flip(d, N_PERM, rng)
            t, h = T[:, j], H[:, j]
            both = (t > 0) & (h > 0)
            # direction on both-positive pairs uses the CLR difference (composition-aware)
            k_up = int((d[both] > 0).sum())
            res.append({"design": label, "pseudocount": PSEUDO, "cutoff": cut, "n_pairs": n, "taxon_id": int(tid),
                        "taxon_name": names.get(tid, str(tid)), "prevalence_all": prev[keep][j],
                        "prev_tumour": int((t > 0).sum()), "prev_host": int((h > 0).sum()),
                        "n_tumour_higher": int((d > 0).sum()), "mean_clr_diff": d.mean(),
                        "p_permutation": p,
                        "n_tumour0_hostpos": int(((t == 0) & (h > 0)).sum()),
                        "n_tumourpos_host0": int(((t > 0) & (h == 0)).sum()),
                        "n_both_zero": int(((t == 0) & (h == 0)).sum()),
                        "n_both_pos": int(both.sum()), "n_both_pos_tumour_higher": k_up,
                        "sign_test_both_pos_p": sign_test_p(k_up, int(both.sum()))})
        r = pd.DataFrame(res)
        r["q_bh"] = bh(r.p_permutation)
        r["zero_driven_frac"] = (r.n_tumour0_hostpos + r.n_tumourpos_host0) / n
        rows.append(r)
        sig = r[r.q_bh < 0.05]
        summ.append({"design": label, "pseudocount": PSEUDO, "cutoff": cut, "n_pairs": n, "genera_present": int((prev > 0).sum()),
                     "genera_tested": len(ids), "n_q_lt_0.05": len(sig),
                     "n_sig_up": int((sig.mean_clr_diff > 0).sum()), "n_sig_down": int((sig.mean_clr_diff < 0).sum()),
                     "original7_still_sig": int(sig.taxon_name.isin(ORIGINAL7).sum()),
                     "n_sig_zero_driven_over_half": int((sig.zero_driven_frac > 0.5).sum()),
                     "sig_genera": ";".join(f"{a}({'+' if b > 0 else '-'})" for a, b in
                                            zip(sig.sort_values('q_bh').taxon_name, sig.sort_values('q_bh').mean_clr_diff))})
        print(label, PSEUDO, cut, len(ids), len(sig), flush=True)

long = pd.concat(rows, ignore_index=True)
long.to_csv(OUTD / "results_long.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(summ).to_csv(OUTD / "summary.tsv", sep="\t", index=False, float_format="%.6g")
o7 = long[long.taxon_name.isin(ORIGINAL7) & (long.pseudocount == 0.5)].pivot_table(index=["design", "taxon_name"], columns="cutoff",
                                                       values="q_bh")
o7.to_csv(OUTD / "original7_across_cutoffs.tsv", sep="\t", float_format="%.3g")
print(pd.DataFrame(summ).drop(columns="sig_genera").to_string())
