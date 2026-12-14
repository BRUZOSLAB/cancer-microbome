#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 03_patterns_decontam.py
# Purpose: T4 checks (1) pattern and (2) decontam frequency, ALL 563 samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/03_patterns_decontam.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/03_patterns_decontam.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""03_patterns_decontam.py - T4 checks (1) pattern and (2) decontam frequency, ALL 563 samples.

Inputs: tables/genus_counts_long.tsv, tables/samples_all.tsv (01_build_counts.py).
Counts are atlas v5 merged reads (Kraken2 clade reads + Kaiju extra reads, Kaiju
host-noise genera without Kaiju reads); detection = the atlas union rule.

Concentration proxy (stated once, used everywhere):
  PRIMARY  load = merged genus-resolved microbial reads per million sequenced read
           pairs (N_merged / raw pairs x 1e6). A reagent contaminant of constant DNA
           mass gives a constant number of reads per sequenced pair, so its share of
           the microbial reads is proportional to 1/load.
  SECONDARY N = merged genus-resolved microbial reads (absolute count).
Frequency = the taxon's merged reads / N_merged (the atlas relative abundance).
decontam is run on native libraries (WGA distorts both load and frequency) and,
as a sensitivity row, on all 563.

Outputs: tables/t4_prevalence_by_facet.tsv, tables/t4_patterns.tsv,
         tables/decontam_all_genera.tsv, figures/t4_dilution.png
"""
import sys
sys.dont_write_bytecode = True
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stats_np as S  # noqa: E402

C = HERE.parent
T = C / "tables"
rng = np.random.default_rng(20261016)

HUMAN = {  # genus -> habitat class (human-associated); matched on the Kraken2 genus name
    "Cutibacterium": "skin", "Staphylococcus": "skin", "Corynebacterium": "skin", "Micrococcus": "skin",
    "Kocuria": "skin", "Lawsonella": "skin", "Dermacoccus": "skin", "Anaerococcus": "skin",
    "Streptococcus": "oral", "Neisseria": "oral", "Rothia": "oral", "Parvimonas": "oral", "Lautropia": "oral",
    "Gemella": "oral", "Veillonella": "oral", "Haemophilus": "oral", "Actinomyces": "oral",
    "Enterococcus": "gut", "Bacteroides": "gut", "Phocaeicola": "gut", "Faecalibacterium": "gut",
    "Alistipes": "gut", "Blautia": "gut", "Ruminococcus": "gut", "Bifidobacterium": "gut",
    "Parabacteroides": "gut", "Prevotella": "gut", "Segatella": "gut", "Akkermansia": "gut",
    "Roseburia": "gut", "Agathobacter": "gut", "Lachnospira": "gut", "Coprococcus": "gut", "Simiaoa": "gut",
    "Escherichia": "gut", "Klebsiella": "gut", "Providencia": "gut", "Lactobacillus": "gut", "Dialister": "gut",
    "Gardnerella": "vaginal",
}
CONTROLS = {  # calibration of the pattern/decontam tests on this data set
    "Vibrio": "marine_control", "Endozoicomonas": "marine_control", "Arcobacteraceae": "marine_control",
    "Pseudoalteromonas": "marine_control", "Psychrobacter": "marine_control", "Shewanella": "marine_control",
    "Brevundimonas": "run_contaminant_control", "Agrobacterium": "run_contaminant_control",
    "Leclercia": "T5", "Renibacterium": "T5",
}

g = pd.read_csv(T / "genus_counts_long.tsv", sep="\t")
s = pd.read_csv(T / "samples_all.tsv", sep="\t")
s["disease"] = s.group
s["prep"] = s.dna_prep
samples = s.set_index("sample_code")
nS = len(s)

# ---------------------------------------------------------------- decontam on every genus
def decontam_rows(sub_s, label, minr=1):
    out = []
    conc1 = sub_s.set_index("sample_code").load_per_M_raw
    conc2 = sub_s.set_index("sample_code").N_merged
    gg = g[g.sample_code.isin(sub_s.sample_code)]
    nm = g.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name
    for tid, x in gg.groupby("taxon_id"):
        name = nm[tid]
        x = x[x.merged_reads >= minr]
        if len(x) < 10:
            continue
        f = x.set_index("sample_code").merged_rel
        p1, n1, sl1 = S.decontam_frequency(f.values, conc1.reindex(f.index).values)
        p2, n2, sl2 = S.decontam_frequency(f.values, conc2.reindex(f.index).values)
        out.append(dict(set=label, min_reads=minr, taxon_id=tid, taxon_name=name, n_present=n1, n_detected=int(x.detected.sum()),
                        decontam_p_load=p1, slope_load=sl1, decontam_p_N=p2, slope_N=sl2))
    return pd.DataFrame(out)


native = s[s.dna_prep == "native"]
dc = pd.concat([decontam_rows(native, "native"), decontam_rows(s, "all"),
                decontam_rows(native, "native_ge5", 5), decontam_rows(s, "all_ge5", 5)])
dc["contaminant_load"] = dc.decontam_p_load < 0.1
dc["contaminant_N"] = dc.decontam_p_N < 0.1
dc["class"] = dc.taxon_name.map(lambda n: HUMAN.get(n, CONTROLS.get(n, "")))
dc.sort_values(["set", "decontam_p_load"]).to_csv(T / "decontam_all_genera.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- per-taxon patterns
g["taxon_name"] = g.taxon_id.map(g.drop_duplicates("taxon_id").set_index("taxon_id").taxon_name)
taxa = g[g.taxon_name.isin(list(HUMAN) + list(CONTROLS))][["taxon_id", "taxon_name", "atlas_name"]].drop_duplicates(
    "taxon_id")
facets = {"group": s.tissue, "prep": s.dna_prep, "disease": s.group, "country": s.country_name,
          "flowcell": s.flowcell}
prev_rows, pat_rows = [], []
for tid, name, aname in taxa.itertuples(index=False):
    x = g[g.taxon_id == tid].set_index("sample_code")
    det = s.sample_code.map(x.detected).fillna(False).astype(bool)
    reads = s.sample_code.map(x.merged_reads).fillna(0)
    rel = s.sample_code.map(x.merged_rel).fillna(0.0)
    for fac, lev in facets.items():
        for L, idx in s.groupby(lev).groups.items():
            k, n = int(det.loc[idx].sum()), len(idx)
            lo, hi = S.wilson(k, n)
            prev_rows.append(dict(taxon_id=tid, taxon=name, facet=fac, level=L, n_samples=n, n_detected=k,
                                  prevalence=k / n, ci_low=lo, ci_high=hi,
                                  n_present_ge1=int((reads.loc[idx] > 0).sum()),
                                  median_rel_when_detected=float(rel.loc[idx][det.loc[idx]].median())
                                  if k else np.nan))
    # country heterogeneity among healthy foot (permutation chi-square on detection)
    hf = s[(s.tissue == "healthy_foot")].index
    d_hf, c_hf = det.loc[hf].to_numpy(), s.loc[hf, "country_name"].to_numpy()
    def chi(dv, cv):
        tab = pd.crosstab(cv, dv).reindex(columns=[False, True], fill_value=0).to_numpy(float)
        e = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum()
        with np.errstate(divide="ignore", invalid="ignore"):
            return float(np.nansum((tab - e) ** 2 / np.where(e > 0, e, np.nan)))
    if d_hf.sum() >= 3:
        obs = chi(d_hf, c_hf)
        perm = np.array([chi(rng.permutation(d_hf), c_hf) for _ in range(999)])
        p_country = (1 + (perm >= obs).sum()) / 1000
        n_countries = int(pd.Series(c_hf[d_hf]).nunique())
    else:
        p_country, n_countries = np.nan, int(pd.Series(c_hf[d_hf]).nunique())
    # dilution signature: rel abundance vs microbial load (native, present)
    nat = (s.dna_prep == "native") & (reads > 0)
    rho_rel, p_rel, n_rel = S.spearman(np.log(rel[nat]), np.log(s.load_per_M_raw[nat]))
    abs_per_M = reads / s.raw_pairs * 1e6
    rho_abs, p_abs, _ = S.spearman(np.log(abs_per_M[nat]), np.log(s.load_per_M_raw[nat]))
    nat5 = (s.dna_prep == "native") & (reads >= 5)
    rho_rel5, p_rel5, n_rel5 = S.spearman(np.log(rel[nat5]), np.log(s.load_per_M_raw[nat5]))
    natd = (s.dna_prep == "native") & det
    rho_rel_d, p_rel_d, n_rel_d = S.spearman(np.log(rel[natd]), np.log(s.load_per_M_raw[natd]))
    # where it is detected
    dd = s[det]
    pat_rows.append(dict(
        taxon_id=tid, taxon=name, atlas_name=aname, habitat=HUMAN.get(name, CONTROLS.get(name, "")),
        n_present=int((reads > 0).sum()), n_detected=int(det.sum()), prevalence_all=det.mean(),
        prev_native=det[s.dna_prep == "native"].mean(), prev_wga=det[s.dna_prep == "wga"].mean(),
        prev_healthy=det[s.group == "healthy"].mean(), prev_tumour=det[s.group == "tumour"].mean(),
        prev_host=det[s.group == "host"].mean(),
        prev_healthy_foot=det[s.tissue == "healthy_foot"].mean(),
        healthy_foot_countries_detected=n_countries, country_heterogeneity_p=p_country,
        rho_rel_vs_load=rho_rel, p_rel_vs_load=p_rel, n_native_present=n_rel,
        rho_rel_vs_load_ge5=rho_rel5, p_rel_vs_load_ge5=p_rel5, n_native_ge5=n_rel5,
        rho_abs_vs_load=rho_abs, p_abs_vs_load=p_abs,
        rho_rel_vs_load_detected=rho_rel_d, p_rel_vs_load_detected=p_rel_d, n_native_detected=n_rel_d,
        median_load_detected=float(dd.load_per_M_raw.median()) if len(dd) else np.nan,
        median_load_all_native=float(s[s.dna_prep == "native"].load_per_M_raw.median()),
        top_flowcell_share=float(dd.flowcell.value_counts(normalize=True).iloc[0]) if len(dd) else np.nan,
        top_flowcell=dd.flowcell.value_counts().index[0] if len(dd) else "",
    ))

pat = pd.DataFrame(pat_rows)
for st_ in ("native", "all", "native_ge5", "all_ge5"):
    d_ = dc[dc.set == st_].set_index("taxon_id")
    pat[f"decontam_p_load_{st_}"] = pat.taxon_id.map(d_.decontam_p_load)
    pat[f"decontam_p_N_{st_}"] = pat.taxon_id.map(d_.decontam_p_N)
    pat[f"decontam_slope_load_{st_}"] = pat.taxon_id.map(d_.slope_load)
pat.sort_values(["habitat", "n_detected"], ascending=[True, False]).to_csv(T / "t4_patterns.tsv", sep="\t",
                                                                         index=False)
pd.DataFrame(prev_rows).to_csv(T / "t4_prevalence_by_facet.tsv", sep="\t", index=False)

# calibration summary: how often decontam calls marine controls / all genera
with open(T / "decontam_calibration.txt", "w") as fh:
  for st_ in ("native", "native_ge5"):
    nat_dc = dc[dc.set == st_]
    fh.write(f"\n## set={st_}\n")
    fh.write("decontam frequency method, native libraries, threshold p < 0.1\n")
    fh.write(f"genera tested (present in >= 10 samples): {len(nat_dc)}\n")
    fh.write(f"called contaminant with load proxy: {int(nat_dc.contaminant_load.sum())}; "
             f"with N proxy: {int(nat_dc.contaminant_N.sum())}\n")
    for n in ["Vibrio", "Endozoicomonas", "Arcobacteraceae", "Pseudoalteromonas", "Psychrobacter", "Shewanella",
              "Brevundimonas", "Agrobacterium", "Leclercia", "Renibacterium"] + list(HUMAN):
        r = nat_dc[nat_dc.taxon_name == n]
        if len(r):
            r = r.iloc[0]
            fh.write(f"{n}: n_present={r.n_present} p_load={r.decontam_p_load:.3g} slope_load={r.slope_load:.2f} "
                     f"p_N={r.decontam_p_N:.3g} slope_N={r.slope_N:.2f}\n")

# ---------------------------------------------------------------- figure: dilution panels
show = ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Streptococcus", "Enterococcus", "Micrococcus",
        "Bacteroides", "Vibrio", "Endozoicomonas", "Brevundimonas"]
fig, axes = plt.subplots(2, 5, figsize=(13, 5.6), sharex=True)
for ax, n in zip(axes.flat, show):
    x = g[g.taxon_name == n].set_index("sample_code")
    ss = s.set_index("sample_code")
    idx = x.index.intersection(ss.index)
    nat = ss.loc[idx, "dna_prep"] == "native"
    ax.scatter(ss.loc[idx[nat], "load_per_M_raw"], x.loc[idx[nat], "merged_rel"], s=5, alpha=0.5,
               color="#2a78d6", label="native")
    ax.scatter(ss.loc[idx[~nat], "load_per_M_raw"], x.loc[idx[~nat], "merged_rel"], s=5, alpha=0.6,
               color="#eb6834", label="WGA")
    xs = np.logspace(np.log10(max(ss.load_per_M_raw.min(), 1e-1)), np.log10(ss.load_per_M_raw.max()), 50)
    fn = x.loc[idx[nat], "merged_rel"]
    if len(fn) > 2:
        cst = np.exp(np.mean(np.log(fn) + np.log(ss.loc[idx[nat], "load_per_M_raw"])))
        ax.plot(xs, cst / xs, color="#52514e", lw=0.8, ls="--", label="f ∝ 1/load")
    r = pat[pat.taxon == n]
    ttl = n if r.empty else f"{n}\np={r.iloc[0].decontam_p_load_native:.2g}, ρ={r.iloc[0].rho_rel_vs_load:.2f}"
    ax.set_title(ttl, fontsize=8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-5, 1.2)
for ax in axes[1]:
    ax.set_xlabel("microbial reads per M sequenced pairs", fontsize=7)
for ax in axes[:, 0]:
    ax.set_ylabel("relative abundance", fontsize=7)
axes[0, 0].legend(fontsize=6, frameon=False)
fig.suptitle("Dilution signature: relative abundance vs microbial load (decontam p, native; Spearman ρ, native)",
             fontsize=9)
fig.tight_layout()
fig.savefig(C / "figures" / "t4_dilution.png", dpi=200)
print(pat[["taxon", "n_detected", "prev_native", "prev_wga", "rho_rel_vs_load", "decontam_p_load_native",
           "decontam_p_N_native", "country_heterogeneity_p"]].to_string())
print(open(T / "decontam_calibration.txt").read())
