#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04_cluster.py
# Purpose: T3: site clustering of atlas detections; ICC, design effect,
#          cluster-bootstrap intervals.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/04_cluster.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/04_cluster.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T3: site clustering of atlas detections; ICC, design effect, cluster-bootstrap intervals.

Detections = the published atlas (v5) detections: atlas/tables/detections_genus_long.tsv with
detected == True, healthy samples of atlas/tables/samples.tsv. Checked against atlas_genus.tsv n_detected.

Per tissue x genus x clustering level (location_name; country_name):
  ICC: one-way ANOVA estimator for binary data (Fleiss 1981; Ridout, Demetrio & Firth 1999)
       MSB = (sum y_i^2/n_i - Y^2/N)/(k-1);  MSW = (Y - sum y_i^2/n_i)/(N-k)
       n0  = (N - sum n_i^2/N)/(k-1);       ICC = (MSB - MSW)/(MSB + (n0-1) MSW)
       (can be negative; icc_trunc = max(ICC, 0) is used for the design effect)
  DEFF = 1 + (m_w - 1) * icc_trunc with m_w = sum n_i^2 / N (size-weighted cluster size);
       n_eff = N / DEFF; design-effect Wilson = Wilson(p * n_eff, n_eff)
  Cluster bootstrap: resample clusters with replacement (B = 10,000, seed 20261016),
       prevalence* = sum y*/sum n*, percentile 2.5/97.5; DEFF_boot = var*/(p(1-p)/N)
  Naive Wilson (as the atlas) beside them.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, OUT, wilson, md_table  # noqa: E402

OUTD = OUT / "T3_clustering"
OUTD.mkdir(exist_ok=True)
B = 10_000
SEED = 20261016

s = pd.read_csv(ROOT / "atlas" / "tables" / "samples.tsv", sep="\t")
det = pd.read_csv(ROOT / "atlas" / "tables" / "detections_genus_long.tsv", sep="\t", low_memory=False)
det = det[det.detected.astype(str) == "True"]
atlas = pd.read_csv(ROOT / "atlas" / "tables" / "atlas_genus.tsv", sep="\t")
chk = det.groupby(["tissue", "taxon_id"]).sample_code.nunique().rename("n_chk").reset_index()
chk = atlas.merge(chk, on=["tissue", "taxon_id"], how="left")
print("atlas rows whose n_detected matches detections_long:", int((chk.n_detected == chk.n_chk).sum()), "of", len(chk))


def icc_anova(y, n):
    y, n = np.asarray(y, float), np.asarray(n, float)
    k, N, Y = len(n), n.sum(), y.sum()
    if k < 2 or N - k <= 0:
        return dict(k=k, N=N, MSB=np.nan, MSW=np.nan, n0=np.nan, icc=np.nan)
    sq = (y ** 2 / n).sum()
    msb = (sq - Y ** 2 / N) / (k - 1)
    msw = (Y - sq) / (N - k)
    n0 = (N - (n ** 2).sum() / N) / (k - 1)
    den = msb + (n0 - 1) * msw
    icc = (msb - msw) / den if den > 0 else np.nan
    return dict(k=k, N=N, MSB=msb, MSW=msw, n0=n0, icc=icc)


rng = np.random.default_rng(SEED)
rows = []
for tissue, st in s.groupby("tissue"):
    codes = st.sample_code.to_numpy()
    dt = det[det.sample_code.isin(codes)]
    taxa = atlas[atlas.tissue == tissue][["taxon_id", "taxon_name", "n_detected", "prevalence",
                                          "prevalence_ci95_low", "prevalence_ci95_high", "flags"]]
    D = (dt.assign(v=1).pivot_table(index="sample_code", columns="taxon_id", values="v", aggfunc="max", fill_value=0)
         .reindex(index=codes, columns=taxa.taxon_id, fill_value=0).to_numpy())
    for level in ("location_name", "country_name"):
        cl = st[level].astype(str).to_numpy()
        ucl, inv = np.unique(cl, return_inverse=True)
        k = len(ucl)
        n_i = np.bincount(inv, minlength=k).astype(float)
        Y_i = np.zeros((k, D.shape[1]))
        np.add.at(Y_i, inv, D)
        N = n_i.sum()
        m_w = (n_i ** 2).sum() / N
        # bootstrap: same cluster draws for every genus of this tissue x level
        if k >= 2:
            draws = rng.integers(0, k, size=(B, k))
            nb = n_i[draws].sum(axis=1)                     # B
            pb = np.stack([Y_i[draws, j].sum(axis=1) for j in range(D.shape[1])], axis=1) / nb[:, None]
            blo, bhi = np.percentile(pb, [2.5, 97.5], axis=0)
            bvar = pb.var(axis=0, ddof=1)
        for j, r in enumerate(taxa.itertuples(index=False)):
            y = Y_i[:, j]
            p = y.sum() / N
            a = icc_anova(y, n_i)
            icc_t = max(a["icc"], 0.0) if np.isfinite(a["icc"]) else np.nan
            deff = 1 + (m_w - 1) * icc_t if np.isfinite(icc_t) else np.nan
            neff = N / deff if np.isfinite(deff) else np.nan
            wl, wh = wilson(p * N, N)
            if np.isfinite(neff):
                al, ah = wilson(p * neff, neff)
            else:
                al = ah = np.nan
            row = {"tissue": tissue, "cluster_level": level.replace("_name", ""), "taxon_id": r.taxon_id,
                   "taxon_name": r.taxon_name, "flags": r.flags, "n_samples": int(N), "n_detected": int(y.sum()),
                   "prevalence": p, "n_clusters": k, "n_clusters_with_detection": int((y > 0).sum()),
                   "mean_cluster_size": N / k, "size_weighted_cluster_size": m_w,
                   "icc_anova": a["icc"], "icc_used": icc_t, "MSB": a["MSB"], "MSW": a["MSW"], "n0": a["n0"],
                   "design_effect": deff, "n_effective": neff,
                   "wilson_naive_low": float(wl), "wilson_naive_high": float(wh),
                   "wilson_deff_low": float(al), "wilson_deff_high": float(ah),
                   "atlas_ci_low": r.prevalence_ci95_low, "atlas_ci_high": r.prevalence_ci95_high,
                   "atlas_n_detected": r.n_detected}
            if k >= 2:
                row |= {"boot_low": blo[j], "boot_high": bhi[j],
                        "design_effect_boot": bvar[j] / (p * (1 - p) / N) if 0 < p < 1 else np.nan}
            row["width_ratio_deff_vs_naive"] = (row["wilson_deff_high"] - row["wilson_deff_low"]) / (wh - wl)
            if k >= 2:
                row["width_ratio_boot_vs_naive"] = (row["boot_high"] - row["boot_low"]) / (wh - wl)
            rows.append(row)
    print(tissue, "done", flush=True)

res = pd.DataFrame(rows)
res["tissue"] = pd.Categorical(res.tissue, ["foot", "mantle", "haemolymph", "unassigned"], ordered=True)
res = res.sort_values(["tissue", "cluster_level", "prevalence"], ascending=[True, False, False])
res.to_csv(OUTD / "atlas_genus_clustered.tsv", sep="\t", index=False, float_format="%.5g")

# summary: foot, genera with >= 5 detections
f = res[(res.tissue == "foot") & (res.n_detected >= 5)]
summ = f.groupby("cluster_level").agg(n_genera=("taxon_id", "size"), icc_median=("icc_anova", "median"),
                                      icc_p25=("icc_anova", lambda x: x.quantile(.25)),
                                      icc_p75=("icc_anova", lambda x: x.quantile(.75)),
                                      share_icc_gt_0_05=("icc_anova", lambda x: (x > .05).mean()),
                                      deff_median=("design_effect", "median"),
                                      deff_boot_median=("design_effect_boot", "median"),
                                      width_ratio_deff_median=("width_ratio_deff_vs_naive", "median"),
                                      width_ratio_boot_median=("width_ratio_boot_vs_naive", "median"),
                                      mean_cluster_size=("mean_cluster_size", "first"),
                                      n_clusters=("n_clusters", "first"))
summ.to_csv(OUTD / "clustering_summary_foot.tsv", sep="\t", float_format="%.4f")
print(summ.to_string())

# ---------------- Vibrio in foot, worked example
st = s[s.tissue == "foot"]
vib = det[(det.taxon_name == "Vibrio") & det.sample_code.isin(st.sample_code)].sample_code.unique()
st = st.assign(vibrio=st.sample_code.isin(vib).astype(int))
lines = ["# Worked example: *Vibrio* in healthy foot", "",
         "Detections: published atlas v5 (atlas/tables/detections_genus_long.tsv, detected == True).", ""]
for level in ("location_name", "country_name"):
    t = st.groupby(level).agg(n_i=("vibrio", "size"), y_i=("vibrio", "sum")).reset_index()
    if level == "location_name":
        t = t.merge(st.drop_duplicates("location_name")[["location_name", "country_name"]], on=level)
    t["p_i"] = t.y_i / t.n_i
    a = icc_anova(t.y_i, t.n_i)
    N, Y = t.n_i.sum(), t.y_i.sum()
    p = Y / N
    m_w = (t.n_i ** 2).sum() / N
    icc_t = max(a["icc"], 0)
    deff = 1 + (m_w - 1) * icc_t
    neff = N / deff
    r = res[(res.tissue == "foot") & (res.cluster_level == level.replace("_name", "")) & (res.taxon_name == "Vibrio")].iloc[0]
    sq = (t.y_i ** 2 / t.n_i).sum()
    lines += [f"## Clusters = {level.replace('_name', '')} (k = {a['k']})", "",
              md_table(t.sort_values("n_i", ascending=False)), "",
              f"- N = {int(N)}, Y = {int(Y)}, p = Y/N = {p:.4f}",
              f"- sum(y_i^2/n_i) = {sq:.3f}",
              f"- MSB = (sum y_i^2/n_i - Y^2/N)/(k-1) = ({sq:.3f} - {Y**2/N:.3f})/{a['k']-1} = {a['MSB']:.4f}",
              f"- MSW = (Y - sum y_i^2/n_i)/(N-k) = ({Y} - {sq:.3f})/{int(N - a['k'])} = {a['MSW']:.4f}",
              f"- n0 = (N - sum n_i^2/N)/(k-1) = {a['n0']:.3f}",
              f"- ICC = (MSB - MSW)/(MSB + (n0-1)MSW) = **{a['icc']:.4f}**",
              f"- size-weighted cluster size m_w = sum n_i^2/N = {m_w:.2f}; DEFF = 1 + (m_w-1)ICC = **{deff:.2f}**",
              f"- effective n = N/DEFF = {neff:.1f}",
              f"- naive Wilson 95%: {r.wilson_naive_low:.3f}-{r.wilson_naive_high:.3f} (atlas: {r.atlas_ci_low:.3f}-{r.atlas_ci_high:.3f})",
              f"- design-effect Wilson 95%: {r.wilson_deff_low:.3f}-{r.wilson_deff_high:.3f}",
              f"- cluster bootstrap 95% (resample {level.replace('_name', '')}s, B = {B:,}): {r.boot_low:.3f}-{r.boot_high:.3f};"
              f" bootstrap DEFF = {r.design_effect_boot:.2f}",
              f"- width ratio vs naive: DEFF-Wilson {r.width_ratio_deff_vs_naive:.2f}x, bootstrap {r.width_ratio_boot_vs_naive:.2f}x", ""]
(OUTD / "vibrio_foot_worked_example.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
