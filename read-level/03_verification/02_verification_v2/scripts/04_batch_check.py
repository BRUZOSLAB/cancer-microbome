# ------------------------------------------------------------------------------
# 04_batch_check.py
# Purpose: Does detection of each atlas genus follow the sequencing flowcell
#          rather than biology? Fisher tests per flowcell, Cramer's V, and
#          permutation tests within country and location.
# Inputs:  atlas tables; manifests/flowcell_map.tsv.
# Outputs: verification_v2/batch/batch_check_genus.tsv,
#          flowcell_prevalence.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/02_verification_v2/scripts/04_batch_check.py
# ------------------------------------------------------------------------------
"""Does detection of each atlas genus follow the sequencing batch rather than biology?

Healthy samples of the v2 atlas (detection: >=10 reads and >=1%). For every genus
detected in >= 5 samples:
  flowcell_top      the flowcell where it is most enriched: prevalence there vs
                    elsewhere, Fisher exact p (BH over all genus x flowcell tests)
  V_flowcell/V_country/V_location/V_year   Cramer's V of detection vs each factor
  p_fc_within_country / p_fc_within_location   permutation tests (5,000): shuffle
                    flowcell labels within each country (or sampling location) that
                    used >= 2 flowcells, and ask whether detection still depends on
                    flowcell. Small p = a batch effect that geography cannot explain;
                    the location version is the stricter one.
  rho_leak          Spearman of relative abundance vs the share of pairs the second
                    host screen removed (a proxy for how much host leaked in run 1).
                    Host-derived noise would rise with it.
  rho_depth         Spearman vs refined read pairs.
Writes verification_v2/batch/batch_check_genus.tsv and flowcell_prevalence.tsv.
"""
import glob
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, spearmanr, chi2_contingency

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
O = f"{A}/verification_v2/batch"
FOCUS = ["Leclercia", "Renibacterium", "Poseidonibacter", "Arcobacter", "Vibrio", "Endozoicomonas"]
rng = np.random.default_rng(26)

ra = pd.read_csv(f"{A}/atlas/tables/rel_abundance_genus_per_sample.tsv", sep="\t").set_index("sample_code")
sm = pd.read_csv(f"{A}/atlas/tables/samples.tsv", sep="\t").set_index("sample_code")
st = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob(f"{A}/results/04_refined/*.refine.stats.tsv")).set_index("sample")
sm = sm.join(st)
sm["leak"] = 1 - sm.pairs_after_host_v2 / sm.pairs_after_fastp
det = ra.notna() & (ra > 0)
ra = ra.fillna(0)


def cramers_v(x, f):
    t = pd.crosstab(x, f)
    if t.shape[0] < 2 or t.shape[1] < 2:
        return np.nan
    c2 = chi2_contingency(t, correction=False)[0]
    return np.sqrt(c2 / (t.values.sum() * (min(t.shape) - 1)))


def chi2_codes(x, f, k):
    """Pearson chi2 of a 0/1 vector x against integer codes f (0..k-1), vectorised over rows of f."""
    n = x.size; n1 = x.sum()
    if n1 == 0 or n1 == n:
        return np.zeros(f.shape[0]) if f.ndim > 1 else 0.0
    f2 = np.atleast_2d(f)
    tot = np.stack([np.bincount(r, minlength=k) for r in f2])
    one = np.stack([np.bincount(r, weights=x, minlength=k) for r in f2])
    e1 = tot * n1 / n; e0 = tot * (n - n1) / n
    with np.errstate(divide="ignore", invalid="ignore"):
        c = np.nansum((one - e1) ** 2 / e1, axis=1) + np.nansum((tot - one - e0) ** 2 / e0, axis=1)
    return c if f.ndim > 1 else c[0]


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def stratified_perms(level):
    """Flowcell codes permuted within each stratum (country or location) that has >= 2 flowcells."""
    multi = sm.groupby(level).flowcell.nunique()
    st_ = sm[sm[level].isin(multi[multi > 1].index)]
    codes, levels = pd.factorize(st_.flowcell)
    groups = [np.where(st_[level].values == c)[0] for c in st_[level].unique()]
    perm = np.empty((5000, len(st_)), dtype=int)
    for i in range(5000):
        v = codes.copy()
        for gi in groups:
            v[gi] = rng.permutation(v[gi])
        perm[i] = v
    return st_.index, codes, len(levels), perm


STRATA = {"country": stratified_perms("country_name"), "location": stratified_perms("location_name")}
for k, (idx, _, _, _) in STRATA.items():
    print(f"within-{k} test uses {len(idx)} samples")

rows, fprev = [], []
for col in ra.columns:
    g = col.split(" [")[0]
    d = det[col].reindex(sm.index).fillna(False)
    if d.sum() < 5:
        continue
    best = None
    for fc, idx in sm.groupby("flowcell").groups.items():
        a = d.loc[idx].sum(); n = len(idx); b = d.sum() - a; m = len(sm) - n
        p = fisher_exact([[a, n - a], [b, m - b]], alternative="greater")[1]
        fprev.append((g, fc, n, a, a / n, b / m if m else np.nan, p))
        if best is None or p < best[-1]:
            best = (fc, n, a, a / n, b / m, p)
    p_within = {}
    for k, (idx, codes, K, perm) in STRATA.items():
        ds = d.loc[idx].values.astype(float)
        obs = chi2_codes(ds, codes, K)
        p_within[k] = (1 + np.sum(chi2_codes(ds, perm, K) >= obs - 1e-9)) / 5001
    rows.append(dict(
        genus=g, n_detected=int(d.sum()), prevalence=d.mean(),
        flowcell_top=best[0], n_top_flowcell=best[1], prev_top_flowcell=best[3], prev_elsewhere=best[4],
        p_fisher_top=best[5],
        V_flowcell=cramers_v(d, sm.flowcell), V_country=cramers_v(d, sm.country_name),
        V_location=cramers_v(d, sm.location_name), V_year=cramers_v(d, sm.sampling_year),
        p_fc_within_country=p_within["country"], p_fc_within_location=p_within["location"],
        rho_leak=spearmanr(ra[col].reindex(sm.index).fillna(0), sm.leak)[0],
        rho_depth=spearmanr(ra[col].reindex(sm.index).fillna(0), sm.pairs_after_host_v2)[0],
    ))

res = pd.DataFrame(rows)
fp = pd.DataFrame(fprev, columns=["genus", "flowcell", "n_samples", "n_detected", "prev_in_flowcell", "prev_elsewhere", "p_fisher"])
fp["q_bh"] = bh(fp.p_fisher)
fp = fp.sort_values("p_fisher")
qtop = fp.groupby("genus").q_bh.min()
res["q_top_flowcell"] = res.genus.map(qtop)
res["q_fc_within_country"] = bh(res.p_fc_within_country)
res["q_fc_within_location"] = bh(res.p_fc_within_location)
# batch: flowcell still matters within sampling sites (strongest), or both the
# enrichment and the within-country test agree
res["batch_call"] = np.select(
    [res.q_fc_within_location < 0.05,
     (res.q_top_flowcell < 0.05) & (res.q_fc_within_country < 0.05),
     (res.q_top_flowcell < 0.05) | (res.q_fc_within_country < 0.05)],
    ["batch", "batch", "possible_batch"], "no_batch_signal")
res = res.sort_values("p_fc_within_country")
import os; os.makedirs(O, exist_ok=True)
res.to_csv(f"{O}/batch_check_genus.tsv", sep="\t", index=False, float_format="%.4g")
fp.to_csv(f"{O}/flowcell_prevalence.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250)
print(res[res.genus.isin(FOCUS)].to_string(index=False))
print(res.batch_call.value_counts().to_string())
print(res.head(15)[["genus", "n_detected", "flowcell_top", "prev_top_flowcell", "prev_elsewhere", "q_top_flowcell", "q_fc_within_country", "q_fc_within_location", "rho_leak", "batch_call"]].to_string(index=False))
