#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# quick_checks.py
# Purpose: two checks that decide how the paired tumour-vs-host result is
#          framed in the talk.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python quick_checks.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/quick_checks.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""quick_checks.py - two checks that decide how the paired tumour-vs-host result is framed in the talk.

1. Tissue- and prep-matched contrast: healthy WGA haemolymph (n=6) vs tumour WGA haemolymph (n=35).
   Same tissue, same library chemistry, different animals. If the "lower in tumour" genera are also
   low in healthy haemolymph, the paired signal is a tissue effect; if they are high there, it points
   to disease.
2. Dose-response inside tumours: share of each genus vs the WGS cancer-DNA fraction
   (D_tumour_burden), separately for native and WGA tumours, plus total microbial load vs burden.

Counts: Bracken genus reads from results/09_tables/counts_long.parquet (host artefacts and Homo
removed); share = genus reads / all genus reads of the sample. Descriptive checks; permutation p
values are exploratory and not corrected beyond the 7 genera shown.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
rng = np.random.default_rng(20261021)
GENERA = ["Acinetobacter", "Psychrobacter", "Stenotrophomonas", "Endozoicomonas",
          "Staphylococcus", "Cutibacterium", "Corynebacterium", "Vibrio"]

d = pd.read_parquet(ROOT / "results/09_tables/counts_long.parquet")
d = d[(d.method == "bracken") & (d["rank"] == "genus") & ~d.is_host_artifact & (d.taxon_name != "Homo")]
tot = d.groupby("sample_code").reads.sum()
wide = d.pivot_table(index="sample_code", columns="taxon_name", values="reads", aggfunc="sum", fill_value=0)
md = pd.read_csv(ROOT / "results/09_tables/sample_metadata.tsv", sep="\t").set_index("sample_code")
md = md.loc[md.index.intersection(wide.index)]
wide = wide.loc[md.index]
tot = tot.loc[md.index]


def group(r):
    ds, t, p = r.disease_status, r.tissue_name, r.dna_prep
    if ds == "healthy":
        return f"healthy_{t}_{p}"
    if ds == "tumor":
        return f"tumour_haemolymph_{p}"
    return f"host_tissue_{p}"


md["group"] = md.apply(group, axis=1)
share = wide.div(tot.replace(0, np.nan), axis=0).fillna(0)
logs = np.log10(share + 1e-5)

rows = []
for g, idx in md.groupby("group").groups.items():
    for gen in GENERA:
        if gen not in wide.columns:
            continue
        r, s = wide.loc[idx, gen], share.loc[idx, gen]
        rows.append({"group": g, "genus": gen, "n": len(idx),
                     "prevalence_rule": float(((r >= 10) & (s >= 0.01)).mean()),
                     "present_any": float((r > 0).mean()),
                     "median_share_pct": float(s.median() * 100),
                     "mean_share_pct": float(s.mean() * 100)})
by_group = pd.DataFrame(rows)
by_group.to_csv(HERE / "check_genus_by_group.tsv", sep="\t", index=False, float_format="%.4g")
by_group["n_microbial_median"] = by_group.group.map(md.assign(t=tot).groupby("group").t.median())


def perm_diff(a, b, B=100_000):
    obs = a.mean() - b.mean()
    x = np.concatenate([a, b])
    n = len(a)
    hits = 0
    for _ in range(B // 1000):
        P = np.array([rng.permutation(x) for _ in range(1000)])
        hits += (np.abs(P[:, :n].mean(1) - P[:, n:].mean(1)) >= abs(obs) - 1e-12).sum()
    return obs, (hits + 1) / (B + 1)


def spearman(x, y):
    rx, ry = pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy()
    return np.corrcoef(rx, ry)[0, 1]


def perm_spearman(x, y, B=20_000):
    obs = spearman(x, y)
    hits = sum(abs(spearman(x, rng.permutation(y))) >= abs(obs) - 1e-12 for _ in range(B))
    return obs, (hits + 1) / (B + 1)


# --- check 1: tissue- and prep-matched contrast
H = md.index[md.group == "healthy_haemolymph_wga"]
T = md.index[md.group == "tumour_haemolymph_wga"]
c1 = []
for gen in GENERA:
    obs, p = perm_diff(logs.loc[T, gen].to_numpy(), logs.loc[H, gen].to_numpy())
    c1.append({"genus": gen, "n_tumour_wga": len(T), "n_healthy_haem_wga": len(H),
               "median_share_pct_tumour": share.loc[T, gen].median() * 100,
               "median_share_pct_healthy_haem": share.loc[H, gen].median() * 100,
               "mean_log10_diff_tumour_minus_healthy": obs, "perm_p": p})
c1 = pd.DataFrame(c1)
c1.to_csv(HERE / "check1_haemolymph_matched.tsv", sep="\t", index=False, float_format="%.4g")

# --- check 2: dose-response inside tumours
bz = pd.read_csv(ROOT / "analysis_20261016/D_tumour_burden/burden_estimates.tsv", sep="\t").set_index("sample_code")
fcol = [c for c in bz.columns if c.startswith("wgs_dna_fraction") and "unclipped" not in c and not c.endswith(("_lo", "_hi"))][0]
c2 = []
for prep in ("native", "wga"):
    idx = md.index[(md.group == f"tumour_haemolymph_{prep}")].intersection(bz.index)
    f = bz.loc[idx, fcol].astype(float).to_numpy()
    load = np.log10(tot.loc[idx].to_numpy() / md.loc[idx, "nonhost_pairs"].to_numpy() * 1e6 + 1)
    rho, p = perm_spearman(f, load)
    c2.append({"prep": prep, "n": len(idx), "variable": "log10 microbial reads per M non-host pairs",
               "spearman_vs_burden": rho, "perm_p": p})
    for gen in GENERA:
        rho, p = perm_spearman(f, logs.loc[idx, gen].to_numpy())
        c2.append({"prep": prep, "n": len(idx), "variable": f"log10 share {gen}",
                   "spearman_vs_burden": rho, "perm_p": p})
c2 = pd.DataFrame(c2)
c2.to_csv(HERE / "check2_dose_response.tsv", sep="\t", index=False, float_format="%.4g")

pd.set_option("display.width", 220)
print(f"burden column: {fcol}")
print(by_group.pivot(index="genus", columns="group", values="median_share_pct").round(3).to_string())
print()
print(by_group.pivot(index="genus", columns="group", values="prevalence_rule").round(2).to_string())
print()
print(c1.round(4).to_string(index=False))
print()
print(c2.round(3).to_string(index=False))
print()
print("sites of healthy WGA haemolymph:", md.loc[H, ["location_name", "country_name"]].value_counts().to_dict())
print("sites of tumour WGA haemolymph:", md.loc[T, "country_name"].value_counts().to_dict())
