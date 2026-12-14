#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 05_power.py
# Purpose: T7: CLR SDs (recomputed) and power by simulation (numpy).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/05_power.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/05_power.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T7: CLR SDs (recomputed) and power by simulation (numpy).

1. Reproduce the study plan's "CLR SD (foot, detected-only approximation): median 0.244; Vibrio 0.555 (n=269);
   Shewanella 0.294 (n=63)" under several candidate definitions from the atlas tables.
2. Measure the SDs that actually drive the tests (natural-log CLR, the paired_test.py pipeline on
   Bracken genus counts: prevalence >= 0.5 in the tested samples, +0.5, CLR):
     - paired tumour - host difference SD per taxon (n = 17 tiers 1-2; n = 38 all tiers)
     - within-group CLR SD per taxon: healthy foot native, tumour haemolymph native, tumour haemolymph WGA
3. Power by simulation.
   Paired: sign-flip test on |sum d| (the paired_test.py statistic), d ~ N(delta, sigma) or the pooled,
     centred, unit-scaled observed n = 17 differences ("empirical"). The test is scale-invariant, so
     the minimum detectable effect (MDE) is found in units of sigma once and converted with each sigma:
     fold = exp(MDE_std * sigma).
   Healthy haemolymph: two-sample permutation test on |mean difference| (_stats_common
     two_sample_permutation_p statistic) of the 26 existing native tumour haemolymph libraries vs
     n_H = 10, 20, 30, 40 new native healthy haemolymph libraries; CLR ~ N(., sigma) per group.
   alpha: 0.05 (one pre-specified taxon) and 0.05/m (Bonferroni = the BH threshold when one taxon of m
   carries the effect), m = taxa tested in the current n = 17 Bracken-genus test.
   Power target 80%. Sims 4,000 per point, permutation/sign draws 4,000 (p floor 2.5e-4), seed fixed.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, OUT  # noqa: E402

OUTD = OUT / "T7_power"
OUTD.mkdir(exist_ok=True)
SIMS, PERMS, SEED = 4000, 4000, 20261016
rng = np.random.default_rng(SEED)
out_lines = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    out_lines.append(s)


# ------------------------------------------------------------------ 1. The study plan's CLR SD
ra = pd.read_csv(ROOT / "atlas" / "tables" / "rel_abundance_genus_per_sample.tsv", sep="\t", index_col=0)
smp = pd.read_csv(ROOT / "atlas" / "tables" / "samples.tsv", sep="\t").set_index("sample_code")
foot = ra.loc[smp.index[smp.tissue == "foot"]]
X = foot.to_numpy()
cols = foot.columns
det = X > 0
cand = {}
with np.errstate(divide="ignore", invalid="ignore"):
    L = np.where(det, np.log(np.where(det, X, 1)), np.nan)
    L10 = L / np.log(10)
    clr_det = L - np.nanmean(L, axis=1, keepdims=True)          # CLR over each sample's detected genera
    clr_det10 = clr_det / np.log(10)
cand["sd_ln_RA_detected"] = np.nanstd(L, axis=0, ddof=1)
cand["sd_log10_RA_detected"] = np.nanstd(L10, axis=0, ddof=1)
cand["sd_CLR_detected_only_ln"] = np.nanstd(clr_det, axis=0, ddof=1)
cand["sd_CLR_detected_only_log10"] = np.nanstd(clr_det10, axis=0, ddof=1)
cand["sd_RA_detected"] = np.nanstd(np.where(det, X, np.nan), axis=0, ddof=1)
cand["sd_RA_all_samples"] = X.std(axis=0, ddof=1)
ndet = det.sum(axis=0)
sdtab = pd.DataFrame({"genus": cols, "n_detected_foot": ndet, **cand})
sdtab.to_csv(OUTD / "plan_clr_sd_candidates_foot.tsv", sep="\t", index=False, float_format="%.4f")
say("== Study-plan CLR SD check (foot, n =", len(foot), "samples; genera with >= 2 detections) ==")
ok = ndet >= 2
for k, v in cand.items():
    vib = v[[c.startswith("Vibrio [") for c in cols]]
    she = v[[c.startswith("Shewanella [") for c in cols]]
    say(f"  {k:28s} median {np.nanmedian(v[ok]):.3f}   Vibrio {vib[0]:.3f}   Shewanella {she[0]:.3f}")
say("  n detected: Vibrio", int(ndet[[c.startswith("Vibrio [") for c in cols]][0]),
    " Shewanella", int(ndet[[c.startswith("Shewanella [") for c in cols]][0]), "(plan: 269 and 63)")

# ------------------------------------------------------------------ 2. measured SDs that drive the tests
counts = pd.read_parquet(ROOT / "results" / "09_tables" / "counts_long.parquet")
counts = counts[(~counts.is_host_artifact) & (counts.method == "bracken") & (counts["rank"] == "genus")]
md = pd.read_csv(ROOT / "results" / "09_tables" / "sample_metadata.tsv", sep="\t")


def group_clr_sd(codes):
    w = (counts[counts.sample_code.isin(codes)].groupby(["sample_code", "taxon_id"]).reads.sum()
         .unstack(fill_value=0).reindex(codes).fillna(0).to_numpy(float))
    keep = (w > 0).mean(axis=0) >= 0.5
    x = np.log(w[:, keep] + 0.5)
    clr = x - x.mean(axis=1, keepdims=True)
    return clr.std(axis=0, ddof=1), int(keep.sum())


sd_rows = []
for name, m in [("healthy_foot_native", (md.disease_status == "healthy") & (md.tissue_name == "foot")),
                ("tumour_haemolymph_native", (md.disease_status == "tumor") & (md.dna_prep == "native")),
                ("tumour_haemolymph_wga", (md.disease_status == "tumor") & (md.dna_prep == "wga")),
                ("healthy_mantle_native", (md.disease_status == "healthy") & (md.tissue_name == "mantle"))]:
    sd, k = group_clr_sd(list(md.sample_code[m]))
    sd_rows.append({"quantity": f"within-group CLR SD, {name}", "n_samples": int(m.sum()), "n_taxa": k,
                    "median": np.median(sd), "p25": np.quantile(sd, .25), "p75": np.quantile(sd, .75)})
pr = pd.read_csv(OUT / "paired_all_tiers" / "paired_results_bracken_genus.tsv", sep="\t")
for dsg in ["tiers12_n17", "all38", "tiers123_n22", "tier1_n9"]:
    v = pr[pr.design == dsg].sd_clr_diff
    sd_rows.append({"quantity": f"paired CLR difference SD, {dsg}", "n_samples": int(pr[pr.design == dsg].n_pairs.iloc[0]),
                    "n_taxa": len(v), "median": v.median(), "p25": v.quantile(.25), "p75": v.quantile(.75)})
sds = pd.DataFrame(sd_rows)
sds.to_csv(OUTD / "measured_clr_sds.tsv", sep="\t", index=False, float_format="%.3f")
say("\n== measured SDs (natural-log CLR, Bracken genus, paired_test.py pipeline) ==")
say(sds.to_string(index=False))
m_tested = int((pr.design == "tiers12_n17").sum())
sig_pair17 = float(pr[pr.design == "tiers12_n17"].sd_clr_diff.median())
sig_tum = float(sds[sds.quantity.str.contains("tumour_haemolymph_native")]["median"].iloc[0])
sig_foot = float(sds[sds.quantity.str.contains("healthy_foot_native")]["median"].iloc[0])

# empirical residual pool for the paired simulation: n = 17 differences, centred and unit-scaled per taxon
clr17 = None
emp = []
c38 = pd.read_csv(OUT / "paired_all_tiers" / "clr_matrix_all38_bracken_genus.tsv", sep="\t")
pairs = pd.read_csv(ROOT / "results" / "10_pairs" / "pairs.tsv", sep="\t")
n38 = len(pairs)
D = c38.iloc[:n38, 2:].to_numpy() - c38.iloc[n38:, 2:].to_numpy()
D17 = D[(pairs.tier <= 2).to_numpy()]
for j in range(D17.shape[1]):
    d = D17[:, j] - D17[:, j].mean()
    if d.std(ddof=1) > 0:
        emp.append(d / d.std(ddof=1))
emp = np.concatenate(emp)


# ------------------------------------------------------------------ 3. power
def paired_power(n, delta_std, alpha, dist, Z_cache={}):
    key = (n, dist)
    if key not in Z_cache:
        r = np.random.default_rng(SEED + n + (0 if dist == "normal" else 999))
        Z = r.standard_normal((SIMS, n)) if dist == "normal" else r.choice(emp, size=(SIMS, n))
        S = r.choice((-1.0, 1.0), size=(PERMS, n))
        Z_cache[key] = (Z, S)
    Z, S = Z_cache[key]
    d = Z + delta_std
    obs = np.abs(d.sum(axis=1))
    stats = np.abs(d @ S.T)                                   # SIMS x PERMS
    p = ((stats >= obs[:, None] - 1e-12).sum(axis=1) + 1) / (PERMS + 1)
    return float((p <= alpha).mean())


def two_sample_power(n_a, n_b, delta_std, alpha, Z_cache={}):
    key = (n_a, n_b)
    n = n_a + n_b
    if key not in Z_cache:
        r = np.random.default_rng(SEED + 7 * n_b)
        Z = r.standard_normal((SIMS, n))
        P = np.argsort(r.random((PERMS, n)), axis=1)[:, :n_a]  # indices of group A under permutation
        A = np.zeros((PERMS, n))
        np.put_along_axis(A, P, 1.0, axis=1)
        Z_cache[key] = (Z, A)
    Z, A = Z_cache[key]
    v = Z.copy()
    v[:, :n_a] += delta_std
    tot = v.sum(axis=1)
    obs = np.abs(v[:, :n_a].mean(axis=1) - v[:, n_a:].mean(axis=1))
    sa = v @ A.T                                              # SIMS x PERMS
    st = np.abs(sa / n_a - (tot[:, None] - sa) / n_b)
    p = ((st >= obs[:, None] - 1e-12).sum(axis=1) + 1) / (PERMS + 1)
    return float((p <= alpha).mean())


def mde(fn, target=0.8, lo=0.0, hi=4.0, tol=0.005):
    if fn(hi) < target:
        return np.nan
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if fn(mid) >= target:
            hi = mid
        else:
            lo = mid
    return hi


alphas = {"0.05": 0.05, f"0.05/{m_tested}": 0.05 / m_tested}
rows = []
for n in (9, 17, 22, 38):
    for an, a in alphas.items():
        for dist in ("normal", "empirical"):
            ds = mde(lambda x: paired_power(n, x, a, dist))
            rows.append({"design": "paired sign-flip", "n": n, "alpha": an, "dist": dist, "mde_std": ds,
                         "fold_at_measured_paired_sd": np.exp(ds * sig_pair17),
                         "measured_paired_sd": sig_pair17, "fold_at_sd_1": np.exp(ds), "fold_at_sd_2": np.exp(2 * ds),
                         "power_at_fold_5.6_sd_2": paired_power(n, np.log(5.6) / 2, a, dist)})
            say(rows[-1])
for nh in (10, 20, 30, 40):
    for an, a in alphas.items():
        ds = mde(lambda x: two_sample_power(26, nh, x, a))
        rows.append({"design": "unpaired: 26 tumour haem native vs n_H healthy haem native", "n": nh, "alpha": an,
                     "dist": "normal", "mde_std": ds, "fold_at_measured_within_sd": np.exp(ds * sig_tum),
                     "measured_within_sd": sig_tum, "fold_at_sd_1": np.exp(ds), "fold_at_sd_2": np.exp(2 * ds)})
        say(rows[-1])
pw = pd.DataFrame(rows)
pw.to_csv(OUTD / "power_table.tsv", sep="\t", index=False, float_format="%.4g")

# power curves for the haemolymph design at the measured SD, for the n_H justification
curve = []
for nh in (5, 10, 15, 20, 25, 30, 40, 60, 100):
    for an, a in alphas.items():
        ds = mde(lambda x: two_sample_power(26, nh, x, a))
        curve.append({"n_H": nh, "alpha": an, "mde_std": ds, "fold_at_measured_within_sd": np.exp(ds * sig_tum)})
cv = pd.DataFrame(curve)
cv.to_csv(OUTD / "haemolymph_nH_curve.tsv", sep="\t", index=False, float_format="%.4g")
say(cv.to_string(index=False))

# analytic check of the study plan's burden-regression numbers (unstated assumptions; normal approximation)
from math import sqrt, exp
z = {0.05: 1.959964, 0.05 / m_tested: None}
br = []
for nn in (100, 250, 450):
    for sd in (sig_tum, 2.0):
        # slope per 1 SD of a standardised burden covariate, two-sided alpha 0.05, 80% power
        b = (1.959964 + 0.841621) * sd / sqrt(nn)
        br.append({"n": nn, "clr_residual_sd": sd, "fold_per_1SD_burden": exp(b), "fold_across_4SD": exp(4 * b)})
pd.DataFrame(br).to_csv(OUTD / "burden_regression_analytic.tsv", sep="\t", index=False, float_format="%.3g")
say(pd.DataFrame(br).to_string(index=False))
(OUTD / "power_log.txt").write_text("\n".join(out_lines) + "\n")
