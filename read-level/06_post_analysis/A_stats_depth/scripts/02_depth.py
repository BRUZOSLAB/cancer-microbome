#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_depth.py
# Purpose: T1: depth distribution for all 563 samples and a depth-matched
#          (rarefied) atlas.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/02_depth.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/02_depth.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""T1: depth distribution for all 563 samples and a depth-matched (rarefied) atlas.

N = genus-resolved microbial reads = sum of Kraken2 (conf 0.05) genus clade counts, Arcobacteraceae
merged, Homo excluded (atlas/make_atlas.py load(); reproduces atlas/tables/samples.tsv exactly).

Rarefaction: each sample's genus count vector is subsampled WITHOUT replacement (multivariate
hypergeometric, numpy Generator, seed 20261016) to a common N_t, R iterations. The detection rule is
applied to the subsample exactly as at full depth: reads >= 10 AND reads/N_t >= 1%.
Per (sample, genus): detection probability = share of iterations detected. Matched-depth
prevalence of a group = mean over its retained samples (expected prevalence); the 2.5/97.5%
percentiles over iterations give the rarefaction noise. Samples with N < N_t are dropped from
the matched-depth version only.

Primary (rule A): Kraken2 counts and Kraken2's own rule (the definition of N above).
Secondary (rule B): v5 merged counts (Kraken2 + Kaiju extra reads, Kaiju host-noise genera removed)
with the merged rule, rarefied on N_merged. The published v5 atlas detection is a UNION of three
rules (Kraken2 own, Kaiju own, merged); Kaiju's own-count rule cannot be rarefied on the same
read vector, so neither A nor B is the exact v5 rule. Both are compared against their own
full-depth version and against the published atlas_genus.tsv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, OUT, DATA, MIN_READS, MIN_RA, spearman, kendall_tau_b  # noqa: E402

OUTD = OUT / "T1_depth"
OUTD.mkdir(exist_ok=True)
R = 500
SEED = 20261016

dep = pd.read_csv(DATA / "sample_depth.tsv", sep="\t")
dep["group"] = dep.tissue + "|" + dep.disease_status + "|" + dep.dna_prep
dep["atlas_tissue"] = np.where(dep.disease_status == "healthy", dep.tissue, "")
kg = pd.read_csv(DATA / "kraken_genus_long.tsv", sep="\t")
mg = pd.read_csv(DATA / "merged_genus_long.tsv", sep="\t")
names = dict(zip(kg.taxon_id, kg.taxon_name)) | {t: n for t, n in zip(mg.taxon_id, mg.taxon_name) if t not in set(kg.taxon_id)}
atlas_pub = pd.read_csv(ROOT / "atlas" / "tables" / "atlas_genus.tsv", sep="\t")


# ------------------------------------------------------------------ depth distribution
def qstats(x: pd.Series, col: str) -> dict:
    x = x.astype(float)
    return {f"{col}_n": len(x), f"{col}_min": x.min(), f"{col}_p10": x.quantile(.1), f"{col}_p25": x.quantile(.25),
            f"{col}_median": x.median(), f"{col}_p75": x.quantile(.75), f"{col}_p90": x.quantile(.9),
            f"{col}_max": x.max(), f"{col}_n_lt_1000": int((x < 1000).sum()),
            f"{col}_share_lt_1000": float((x < 1000).mean()),
            f"{col}_min_detectable_RA_at_median": max(MIN_READS / x.median(), MIN_RA) if x.median() > 0 else np.nan}


rows = []
for level, keys in [("all", []), ("disease_status", ["disease_status"]), ("tissue", ["tissue"]),
                    ("tissue_x_disease", ["tissue", "disease_status"]),
                    ("tissue_x_disease_x_prep", ["tissue", "disease_status", "dna_prep"]),
                    ("healthy_atlas_tissue", ["atlas_tissue"])]:
    src = dep if level != "healthy_atlas_tissue" else dep[dep.disease_status == "healthy"]
    for k, g in (src.groupby(keys) if keys else [((), src)]):
        k = k if isinstance(k, tuple) else (k,)
        r = {"level": level, "tissue": "", "disease_status": "", "dna_prep": ""}
        for kk, vv in zip(keys, k):
            r["tissue" if kk == "atlas_tissue" else kk] = vv
        r |= qstats(g.N, "N") | qstats(g.N_merged, "N_merged")
        rows.append(r)
dd = pd.DataFrame(rows)

# matched-depth targets
targets_A = {"P10_all563": int(np.floor(dep.N.quantile(.1))), "P25_all563": int(np.floor(dep.N.quantile(.25))),
             "rule_switch_1000": 1000}
targets_B = {"P10_all563_merged": int(np.floor(dep.N_merged.quantile(.1))), "rule_switch_1000": 1000}
# per-row dropped counts
def row_mask(r):
    m = pd.Series(True, index=dep.index)
    if r["level"] == "healthy_atlas_tissue":
        m &= dep.disease_status == "healthy"
    for c in ("tissue", "disease_status", "dna_prep"):
        if r[c] != "":
            m &= dep[c] == r[c]
    return m


for nm, t in targets_A.items():
    dd[f"n_dropped_at_{t}"] = [int((dep[row_mask(r)].N < t).sum()) for _, r in dd.iterrows()]
for nm, t in targets_B.items():
    dd[f"n_dropped_merged_at_{t}"] = [int((dep[row_mask(r)].N_merged < t).sum()) for _, r in dd.iterrows()]
dd.to_csv(OUTD / "depth_distribution.tsv", sep="\t", index=False, float_format="%.6g")
dep.assign(min_detectable_RA=np.maximum(MIN_READS / dep.N.clip(lower=1), MIN_RA),
           min_detectable_RA_merged=np.maximum(MIN_READS / dep.N_merged.clip(lower=1), MIN_RA)).to_csv(
    OUTD / "depth_per_sample.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame([{"rule": "A_kraken2", "target_name": k, "N_target": v} for k, v in targets_A.items()] +
             [{"rule": "B_merged", "target_name": k, "N_target": v} for k, v in targets_B.items()]).to_csv(
    OUTD / "targets.tsv", sep="\t", index=False)


# ------------------------------------------------------------------ rarefaction
def wide(long, col):
    w = long.pivot_table(index="sample_code", columns="taxon_id", values=col, aggfunc="sum", fill_value=0)
    return w.reindex(dep.sample_code).fillna(0).astype(np.int64)


def full_detect(W, Nvec):
    with np.errstate(invalid="ignore", divide="ignore"):
        return (W >= MIN_READS) & (W / Nvec[:, None] >= MIN_RA)


def rarefy(W, Nvec, Nt, rng):
    """Return per-sample detection probability (samples x genera) and an iteration-level
    detection array kept as counts for group prevalence intervals: det[r, s, g] (bool)."""
    S, G = W.shape
    det = np.zeros((R, S, G), dtype=bool)
    keep = Nvec >= Nt
    thr = max(MIN_READS, int(np.ceil(MIN_RA * Nt)))   # reads >= 10 AND reads/Nt >= 1%
    for s in np.flatnonzero(keep):
        nz = np.flatnonzero(W[s])
        sub = rng.multivariate_hypergeometric(W[s, nz], Nt, size=R, method="marginals")
        det[:, s, nz] = sub >= thr
    return det, keep, thr


GROUPS = {  # name -> mask over dep rows
    **{f"healthy_{t}": (dep.disease_status == "healthy") & (dep.tissue == t)
       for t in ["foot", "mantle", "haemolymph", "unassigned"]},
    **{g: dep.group == g for g in sorted(dep.group.unique()) if not g.split("|")[1] == "healthy"},
}

all_rows, stab_rows, mover_rows = [], [], []
rng = np.random.default_rng(SEED)
for rule, long, col, Ncol, targets in [("A_kraken2", kg, "reads", "N", targets_A),
                                       ("B_merged", mg, "merged_reads", "N_merged", targets_B)]:
    Wdf = wide(long, col)
    W = Wdf.to_numpy()
    gids = Wdf.columns.to_numpy()
    Nvec = dep[Ncol].to_numpy().astype(float)
    full = full_detect(W, Nvec)
    for tname, Nt in targets.items():
        det, keep, thr = rarefy(W, Nvec, Nt, rng)
        pdet = det.mean(axis=0)   # samples x genera
        for gname, gm in GROUPS.items():
            gm = gm.to_numpy()
            n_all, gk = gm.sum(), gm & keep
            n_keep = gk.sum()
            if n_all == 0:
                continue
            prev_full_all = full[gm].mean(axis=0)
            prev_full_kept = full[gk].mean(axis=0) if n_keep else np.full(len(gids), np.nan)
            if n_keep:
                prev_m = pdet[gk].mean(axis=0)
                it = det[:, gk, :].mean(axis=1)          # R x G
                lo, hi = np.percentile(it, [2.5, 97.5], axis=0)
            else:
                prev_m = lo = hi = np.full(len(gids), np.nan)
            nz = (prev_full_all > 0) | (np.nan_to_num(prev_m) > 0)
            for j in np.flatnonzero(nz):
                all_rows.append({"rule": rule, "target": tname, "N_target": Nt, "read_threshold": thr,
                                 "group": gname, "n_samples": int(n_all), "n_retained": int(n_keep),
                                 "n_dropped": int(n_all - n_keep), "taxon_id": int(gids[j]),
                                 "taxon_name": names.get(gids[j], str(gids[j])),
                                 "n_detected_full": int(full[gm, j].sum()),
                                 "prevalence_full_all": prev_full_all[j],
                                 "prevalence_full_retained": prev_full_kept[j],
                                 "prevalence_matched": prev_m[j],
                                 "prevalence_matched_lo_iter": lo[j], "prevalence_matched_hi_iter": hi[j]})
            # ranking stability (genera with prevalence > 0 in either version)
            if n_keep >= 5:
                for ref_name, ref in [("full_all", prev_full_all), ("full_retained", prev_full_kept)]:
                    m = (ref > 0) | (prev_m > 0)
                    if m.sum() < 3:
                        continue
                    top = lambda v, k=20: set(gids[m][np.argsort(-v[m], kind="stable")[:k]])
                    rk_ref = (-ref[m]).argsort().argsort()
                    stab_rows.append({"rule": rule, "target": tname, "N_target": Nt, "group": gname,
                                      "n_samples": int(n_all), "n_retained": int(n_keep), "reference": ref_name,
                                      "n_genera_compared": int(m.sum()),
                                      "spearman": spearman(ref[m], prev_m[m]),
                                      "kendall_tau_b": kendall_tau_b(ref[m], prev_m[m]),
                                      "top10_overlap": len(top(ref, 10) & top(prev_m, 10)),
                                      "top20_overlap": len(top(ref, 20) & top(prev_m, 20)),
                                      "n_genera_ge5pct_full": int((ref >= .05).sum()),
                                      "n_genera_ge5pct_matched": int((prev_m >= .05).sum()),
                                      "n_genera_lost_entirely": int(((ref > 0) & (prev_m == 0)).sum())})
        print(rule, tname, Nt, "done", flush=True)

mat = pd.DataFrame(all_rows)
# within-group ranks and movers
mat["rank_full_all"] = mat.groupby(["rule", "target", "group"]).prevalence_full_all.rank(ascending=False, method="min")
mat["rank_matched"] = mat.groupby(["rule", "target", "group"]).prevalence_matched.rank(ascending=False, method="min")
mat["rank_change"] = mat.rank_full_all - mat.rank_matched     # + = moves up at matched depth
mat["relative_prevalence_matched_over_full"] = mat.prevalence_matched / mat.prevalence_full_retained
mat = mat.sort_values(["rule", "target", "group", "prevalence_full_all"], ascending=[True, True, True, False])
mat.to_csv(OUTD / "atlas_genus_matched_depth.tsv", sep="\t", index=False, float_format="%.5g")
stab = pd.DataFrame(stab_rows)
stab.to_csv(OUTD / "ranking_stability.tsv", sep="\t", index=False, float_format="%.4f")

# named movers: top-25 genera at full depth in each atlas tissue
for (rule, tname, grp), g in mat[mat.group.str.startswith("healthy_")].groupby(["rule", "target", "group"]):
    g = g[(g.prevalence_full_all >= 0.05) | (g.prevalence_matched >= 0.05)]
    if len(g) == 0:
        continue
    g = g.assign(abs_change=(g.prevalence_matched - g.prevalence_full_retained).abs())
    for _, r in g.sort_values("abs_change", ascending=False).head(15).iterrows():
        mover_rows.append(r[["rule", "target", "N_target", "group", "taxon_name", "taxon_id", "prevalence_full_all",
                             "prevalence_full_retained", "prevalence_matched", "rank_full_all", "rank_matched",
                             "rank_change"]].to_dict())
pd.DataFrame(mover_rows).to_csv(OUTD / "named_movers.tsv", sep="\t", index=False, float_format="%.4f")

# published atlas (v5 union) vs rule A full depth, foot: how different are the rules themselves?
pub = atlas_pub[atlas_pub.tissue == "foot"][["taxon_id", "taxon_name", "n_detected", "prevalence", "n_detected_rule"]]
a_full = mat[(mat.rule == "A_kraken2") & (mat.target == "P10_all563") & (mat.group == "healthy_foot")][
    ["taxon_id", "n_detected_full", "prevalence_full_all", "prevalence_matched"]]
cmp_ = pub.merge(a_full, on="taxon_id", how="outer").fillna(0)
cmp_.to_csv(OUTD / "published_v5_vs_ruleA_foot.tsv", sep="\t", index=False, float_format="%.4f")
print("published foot n_detected_rule == recomputed rule A n_detected_full:",
      int((cmp_.n_detected_rule == cmp_.n_detected_full).sum()), "of", len(cmp_))
print("spearman published v5 prevalence vs rule A matched P10 (foot):",
      spearman(cmp_.prevalence, cmp_.prevalence_matched))

# figure: scripts/02b_depth_figure.py
print(stab[stab.group.str.startswith("healthy_")].to_string())
