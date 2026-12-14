#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_paired.py
# Purpose: All-samples paired analysis (decision of 2026-10-16): all 38 pairs
#          first, tiers as caveats.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/03_paired.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/03_paired.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""All-samples paired analysis (decision of 2026-10-16): all 38 pairs first, tiers as caveats.

Reimplements cockle-microbiome/bin/paired_test.py + _stats_common.py in numpy:
  counts_long.parquet (method/rank, Homo removed) -> wide per pair order (tumours then hosts)
  -> prevalence filter (non-zero in >= 0.5 of tested samples) -> +0.5 pseudocount -> CLR
  -> tumour - host -> sign-flip test of |sum d| (exact b/m for n <= 20, else seeded Monte Carlo
  (b+1)/(m+1), Phipson & Smyth) -> BH across taxa. Wilcoxon signed-rank as cross-check.

Design rows:
  all38_pooled        n=38, pooled statistic (= paired_test.py --max-tier 4)
  all38_tier_stratum  n=38, tier as a stratum: T = sum_s sqrt(n_s) * S_s / sqrt(sum_{i in s} d_i^2)
                      (each tier standardised by its own permutation SD, Stouffer weights); same
                      sign-flip null, same Monte Carlo draws as the pooled row
  tiers123 (n=22), tiers12 (n=17), tier1 (n=9)  sensitivity rows (filter recomputed within subset)
Plus: per-tier exact sign-flip p and means for the all-38 taxa; the tier-4 prep diagnostic.
"""
import sys
from math import comb
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, OUT, bh, wilcoxon_signed_rank_p  # noqa: E402

OUTD = OUT / "paired_all_tiers"
OUTD.mkdir(exist_ok=True)
CHUNK = 1 << 16
PSEUDO, MINPREV, EXACT_MAX_N, N_PERM, SEED = 0.5, 0.5, 20, 200_000, 11
COMBOS = [("bracken", "genus"), ("bracken", "species"), ("kaiju", "phylum"), ("kaiju", "species")]

pairs_all = pd.read_csv(ROOT / "results" / "10_pairs" / "pairs.tsv", sep="\t")
counts = pd.read_parquet(ROOT / "results" / "09_tables" / "counts_long.parquet")
counts = counts[~counts.is_host_artifact]
depth = pd.read_csv(OUT / "data" / "sample_depth.tsv", sep="\t").set_index("sample_code")


# ---------------------------------------------------------------- tests (as _stats_common.py)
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
    return b / total, total, "exact"


def mc_sign_flip(d, strata, n_perm, rng):
    """Seeded Monte Carlo, draws exactly as _stats_common.monte_carlo_sign_flip_p.
    Returns (p_pooled, p_stratified); both from the same sign vectors."""
    d = np.asarray(d, np.float64)
    n = d.size
    obs = abs(d.sum())
    us = np.unique(strata)
    masks = [(strata == s) for s in us]
    w = []
    for m in masks:
        ss = np.sqrt((d[m] ** 2).sum())
        w.append(np.sqrt(m.sum()) / ss if ss > 0 else 0.0)
    W = np.zeros(n)
    for m, wi in zip(masks, w):
        W[m] = wi
    dw = d * W
    obs_s = abs(dw.sum())
    b = bs = drawn = 0
    while drawn < n_perm:
        take = min(CHUNK, n_perm - drawn)
        signs = rng.choice((-1.0, 1.0), size=(take, n))
        b += int(np.count_nonzero(np.abs(signs @ d) >= obs - 1e-12))
        bs += int(np.count_nonzero(np.abs(signs @ dw) >= obs_s - 1e-12))
        drawn += take
    return (b + 1) / (n_perm + 1), (bs + 1) / (n_perm + 1)


_COMB = {}


def exact_two_sample_p(a, b):
    """Exact two-sided permutation p on |mean(a)-mean(b)| (b/m, full enumeration, vectorised)."""
    pooled = np.concatenate([a, b]).astype(np.float64)
    n, na = pooled.size, a.size
    key = (n, na)
    if key not in _COMB:
        _COMB[key] = np.array(list(combinations(range(n), na)), dtype=np.int64)
    idx = _COMB[key]
    tot = pooled.sum()
    sa = pooled[idx].sum(axis=1)
    stats = np.abs(sa / na - (tot - sa) / (n - na))
    obs = abs(a.mean() - b.mean())
    return float(np.count_nonzero(stats >= obs - 1e-12) / idx.shape[0])


# ---------------------------------------------------------------- matrix
def build(pairs, method, rank):
    c = counts[(counts.method == method) & (counts["rank"] == rank)]
    used = list(pairs.tumour_code) + list(pairs.host_code)
    w = (c[c.sample_code.isin(used)].groupby(["sample_code", "taxon_id"]).reads.sum()
         .unstack(fill_value=0).reindex(used).fillna(0))
    names = c.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    return w, names


def clr_diffs(w, n_pairs):
    mat = w.to_numpy(np.float64)
    keep = (mat > 0).mean(axis=0) >= MINPREV
    ids = list(w.columns[keep])
    x = np.log(mat[:, keep] + PSEUDO)
    clr = x - x.mean(axis=1, keepdims=True)
    return clr[:n_pairs] - clr[n_pairs:], clr, ids, len(w.columns)


def run_design(pairs, method, rank, label):
    pairs = pairs.reset_index(drop=True)
    n = len(pairs)
    w, names = build(pairs, method, rank)
    D, clr, ids, n_before = clr_diffs(w, n)
    tiers = pairs.tier.to_numpy()
    rng = np.random.default_rng(SEED)
    use_exact = n <= EXACT_MAX_N
    rows = []
    for j, tid in enumerate(ids):
        d = D[:, j]
        p_strat = np.nan
        if np.allclose(d, 0):
            p, mode, m = 1.0, "degenerate", 0
        elif use_exact:
            p, m, mode = exact_sign_flip_p(d)
        else:
            p, p_strat = mc_sign_flip(d, tiers, N_PERM, rng)
            mode, m = "monte-carlo", N_PERM
        r = {"design": label, "taxon_id": int(tid), "taxon_name": names.get(tid, str(tid)), "n_pairs": n,
             "n_tumour_higher": int((d > 0).sum()), "mean_clr_diff": d.mean(), "median_clr_diff": np.median(d),
             "sd_clr_diff": d.std(ddof=1), "p_permutation": p, "p_wilcoxon": wilcoxon_signed_rank_p(d),
             "test_mode": mode, "permutations": m,
             "p_floor": 1.0 / (1 << n) if use_exact else 1.0 / (N_PERM + 1)}
        if not use_exact:
            r["p_tier_stratified"] = p_strat
        for t in sorted(set(tiers)):
            mk = tiers == t
            r[f"tier{t}_n"] = int(mk.sum())
            r[f"tier{t}_mean_diff"] = d[mk].mean()
            r[f"tier{t}_n_tumour_higher"] = int((d[mk] > 0).sum())
            if label.startswith("all38"):
                r[f"tier{t}_p_exact"] = exact_sign_flip_p(d[mk])[0] if not np.allclose(d[mk], 0) else 1.0
        rows.append(r)
    res = pd.DataFrame(rows)
    res["q_bh"] = bh(res.p_permutation)
    if "p_tier_stratified" in res:
        res["q_tier_stratified"] = bh(res.p_tier_stratified)
    res = res.sort_values(["q_bh", "p_permutation"])
    clr_df = pd.DataFrame(clr, columns=[str(i) for i in ids])
    clr_df.insert(0, "role", ["tumour"] * n + ["host"] * n)
    clr_df.insert(0, "sample_code", list(pairs.tumour_code) + list(pairs.host_code))
    return res, clr_df, D, ids, n_before


# ---------------------------------------------------------------- design table with caveats
pt = pairs_all.copy()
pt["prep_mismatch"] = pt.tumour_prep != pt.host_prep
pt["tumour_N_kraken_genus"] = pt.tumour_code.map(depth.N)
pt["host_N_kraken_genus"] = pt.host_code.map(depth.N)
bg = counts[(counts.method == "bracken") & (counts["rank"] == "genus")].groupby("sample_code").reads.sum()
pt["tumour_bracken_genus_reads"] = pt.tumour_code.map(bg)
pt["host_bracken_genus_reads"] = pt.host_code.map(bg)
pt["host_tissue_name"] = pt.host_code.map(depth.tissue_name)
pt["country"] = pt.tumour_code.map(depth.country_name)
pt["caveat"] = pt.tier.map({1: "both native, host foot; tissue confound only",
                            2: "both native, host mantle/adductor; tissue confound only",
                            3: "both WGA; WGA distorts abundance in both members",
                            4: "prep mismatch: disease confounded with library prep (cannot be read as disease)"})
pt["tier4_direction"] = np.where(pt.tier == 4, np.where(pt.tumour_prep == "wga", "tumour_WGA_host_native",
                                                        "tumour_native_host_WGA"), "")
pt.to_csv(OUTD / "pairs_with_caveats.tsv", sep="\t", index=False)

designs = [("all38", pairs_all), ("tiers123_n22", pairs_all[pairs_all.tier <= 3]),
           ("tiers12_n17", pairs_all[pairs_all.tier <= 2]), ("tier1_n9", pairs_all[pairs_all.tier <= 1])]

summary, repro = [], []
for method, rank in COMBOS:
    tag = f"{method}_{rank}"
    allres = []
    for label, pp in designs:
        res, clr_df, D, ids, n_before = run_design(pp, method, rank, label)
        allres.append(res)
        if label == "all38":
            clr_df.to_csv(OUTD / f"clr_matrix_all38_{tag}.tsv", sep="\t", index=False, float_format="%.6g")
            D38, ids38, pp38 = D, ids, pp.reset_index(drop=True)
        rows = {"method_rank": tag, "design": label, "n_pairs": len(pp), "taxa_before": n_before,
                "taxa_tested": len(ids), "n_q_lt_0.05": int((res.q_bh < 0.05).sum()),
                "min_p": res.p_permutation.min(), "p_floor": res.p_floor.iloc[0] if len(res) else np.nan}
        if "q_tier_stratified" in res:
            rows["n_q_strat_lt_0.05"] = int((res.q_tier_stratified < 0.05).sum())
        summary.append(rows)
        if label == "tiers12_n17":   # reproduction check against results/11_paired_test
            ref = pd.read_csv(ROOT / "results" / "11_paired_test" / f"paired_results_{tag}.tsv", sep="\t")
            mm = ref.merge(res, on="taxon_id", suffixes=("_ref", "_new"), how="outer", indicator=True)
            both = mm[mm._merge == "both"]
            repro.append({"method_rank": tag, "ref_taxa": len(ref), "new_taxa": len(res),
                          "taxa_in_both": len(both),
                          "max_abs_diff_mean_clr": float((both.mean_clr_diff_ref - both.mean_clr_diff_new).abs().max()),
                          "max_abs_diff_p": float((both.p_permutation_ref - both.p_permutation_new).abs().max()),
                          "max_abs_diff_q": float((both.q_bh_ref - both.q_bh_new).abs().max()),
                          "max_abs_diff_p_wilcoxon": float((both.p_wilcoxon_ref - both.p_wilcoxon_new).abs().max()),
                          "n_tumour_higher_mismatch": int((both.n_tumour_higher_ref != both.n_tumour_higher_new).sum()),
                          "q<0.05_ref": int((ref.q_bh < 0.05).sum()), "q<0.05_new": int((res.q_bh < 0.05).sum())})
    out = pd.concat(allres, ignore_index=True)
    out.to_csv(OUTD / f"paired_results_{tag}.tsv", sep="\t", index=False, float_format="%.6g")

    # ------------------------------------------------ tier-4 prep diagnostic (all-38 CLR)
    t4 = (pp38.tier == 4).to_numpy()
    tw = t4 & (pp38.tumour_prep == "wga").to_numpy()      # tumour WGA, host native
    hw = t4 & (pp38.host_prep == "wga").to_numpy()        # tumour native, host WGA
    t12 = (pp38.tier <= 2).to_numpy()
    t3 = (pp38.tier == 3).to_numpy()
    diag = []
    for j, tid in enumerate(ids38):
        d = D38[:, j]
        m_tw, m_hw = d[tw].mean(), d[hw].mean()
        disease = (m_tw + m_hw) / 2          # balanced: prep effect cancels if additive
        prep = (m_tw - m_hw) / 2             # WGA-minus-native effect, disease cancels
        p_prep = exact_two_sample_p(d[tw], d[hw]) 
        if np.sign(m_tw) == np.sign(m_hw):
            verdict = "same sign in both prep directions (consistent with disease/tissue)"
        elif abs(prep) > abs(disease):
            verdict = "sign follows prep (WGA side higher)" if prep > 0 else "sign follows prep (native side higher)"
        else:
            verdict = "mixed"
        diag.append({"taxon_id": tid, "n_tumourWGA_hostNative": int(tw.sum()), "n_tumourNative_hostWGA": int(hw.sum()),
                     "mean_diff_tumourWGA_hostNative": m_tw, "mean_diff_tumourNative_hostWGA": m_hw,
                     "tier4_pooled_mean_diff": d[t4].mean(), "balanced_disease_component": disease,
                     "prep_component_WGA_minus_native": prep, "p_exact_prep_split": p_prep,
                     "tiers12_mean_diff": d[t12].mean(), "tier3_mean_diff": d[t3].mean(), "verdict": verdict})
    dg = pd.DataFrame(diag)
    names = out.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    dg.insert(1, "taxon_name", dg.taxon_id.map(names))
    if dg.p_exact_prep_split.notna().any():
        dg["q_prep_split"] = bh(dg.p_exact_prep_split.fillna(1))
    # does the tier-4 pooled direction agree with the clean tiers 1-2 direction?
    dg["tier4_sign_agrees_tiers12"] = np.sign(dg.tier4_pooled_mean_diff) == np.sign(dg.tiers12_mean_diff)
    dg.to_csv(OUTD / f"tier4_prep_diagnostic_{tag}.tsv", sep="\t", index=False, float_format="%.6g")
    from common import spearman
    summary.append({"method_rank": tag, "design": "tier4_diagnostic",
                    "n_pairs": int(t4.sum()), "taxa_tested": len(dg),
                    "spearman_prep_component_vs_tier4_pooled": spearman(dg.prep_component_WGA_minus_native,
                                                                        dg.tier4_pooled_mean_diff),
                    "spearman_disease_component_vs_tiers12": spearman(dg.balanced_disease_component,
                                                                      dg.tiers12_mean_diff),
                    "spearman_tier4_pooled_vs_tiers12": spearman(dg.tier4_pooled_mean_diff, dg.tiers12_mean_diff),
                    "n_sign_follows_prep": int(dg.verdict.str.startswith("sign follows prep").sum()),
                    "n_same_sign_both_directions": int(dg.verdict.str.startswith("same sign").sum()),
                    "n_prep_split_q_lt_0.05": int((dg.get("q_prep_split", pd.Series(dtype=float)) < 0.05).sum())})
    print(tag, "done", flush=True)

pd.DataFrame(summary).to_csv(OUTD / "summary_by_design.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(repro).to_csv(OUTD / "reproduction_check_n17.tsv", sep="\t", index=False, float_format="%.3g")
print(pd.DataFrame(repro).to_string())
print(pd.DataFrame(summary).to_string())
