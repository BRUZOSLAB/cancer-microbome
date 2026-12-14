# ------------------------------------------------------------------------------
# 07_batch_site_year.py
# Purpose: Stricter batch test: flowcell labels shuffled within site x year
#          strata (5,000 permutations, BH across genera).
# Inputs:  atlas tables; manifests/flowcell_map.tsv.
# Outputs: verification_v2/batch/batch_within_site_year.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/02_verification_v2/scripts/07_batch_site_year.py
# ------------------------------------------------------------------------------
"""Flowcell effect within sampling site AND year (stricter than 04_batch_check.py).

04_batch_check.py shuffled flowcell labels within locations, but at several sites
different flowcells also mean different sampling years (e.g. Nykobing Mors 2017 vs
2019), so a site-level "flowcell" effect can be a year effect. Here labels are
shuffled within location x year strata that used >= 2 flowcells (5,000 permutations,
BH across genera). Writes batch/batch_within_site_year.tsv.
"""
import os
import numpy as np
import pandas as pd

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v2"
rng = np.random.default_rng(3)
sm = pd.read_csv(f"{A}/atlas/tables/samples.tsv", sep="\t").set_index("sample_code")
ra = pd.read_csv(f"{A}/atlas/tables/rel_abundance_genus_per_sample.tsv", sep="\t").set_index("sample_code").reindex(sm.index).fillna(0)
sm["stratum"] = sm.location_name + "|" + sm.sampling_year.astype(str)
multi = sm.groupby("stratum").flowcell.nunique()
st = sm[sm.stratum.isin(multi[multi > 1].index)]
print("site-year strata with >= 2 flowcells:", (multi > 1).sum(), "samples", len(st))
codes, lv = pd.factorize(st.flowcell); K = len(lv)
groups = [np.where(st.stratum.values == c)[0] for c in st.stratum.unique()]
P = np.empty((5000, len(st)), int)
for i in range(5000):
    v = codes.copy()
    for g in groups:
        v[g] = rng.permutation(v[g])
    P[i] = v


def chi(x, f):
    n = x.size; n1 = x.sum()
    if n1 in (0, n):
        return np.zeros(f.shape[0])
    tot = np.stack([np.bincount(r, minlength=K) for r in f])
    one = np.stack([np.bincount(r, weights=x, minlength=K) for r in f])
    e1 = tot * n1 / n; e0 = tot * (n - n1) / n
    with np.errstate(all="ignore"):
        return np.nansum((one - e1) ** 2 / e1, 1) + np.nansum((tot - one - e0) ** 2 / e0, 1)


bt = pd.read_csv(f"{V}/batch/batch_check_genus.tsv", sep="\t")
out = []
for g in bt.genus:
    col = [c for c in ra.columns if c.split(" [")[0] == g][0]
    x = (ra.loc[st.index, col] > 0).values.astype(float)
    if x.sum() < 3:
        continue
    o = chi(x, codes[None, :])[0]
    out.append((g, (1 + (chi(x, P) >= o - 1e-9).sum()) / 5001))
r = pd.DataFrame(out, columns=["genus", "p_within_site_year"])
n = len(r); o = np.argsort(r.p_within_site_year.values)
q = np.empty(n); q[o] = np.minimum.accumulate((r.p_within_site_year.values[o] * n / np.arange(1, n + 1))[::-1])[::-1]
r["q"] = np.minimum(q, 1)
r = r.merge(bt[["genus", "batch_call", "n_detected"]], on="genus")
r.to_csv(f"{V}/batch/batch_within_site_year.tsv", sep="\t", index=False, float_format="%.4g")
print(r.sort_values("p_within_site_year").head(25).to_string(index=False))
