#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_stats.py
# Purpose: Correlations (Spearman, Kendall, bootstrap CI), partial correlations
#          with covariates, group tests, regression, sensitivity subsets and
#          per-genus CLR correlations.
# Inputs:  tables/ from 01_build_tables.py.
# Outputs: tables/stats_*.tsv, per_genus_clr_correlations.tsv,
#          human_removal_outliers.tsv.
# Run:     source read-level/config/paths.env && python read-level/05_early_qc_and_reports/03_human_removal_vs_contaminants/scripts/02_stats.py
# Note:    Needs scipy and statsmodels (config/envs/stats.requirements.txt).
# ------------------------------------------------------------------------------
"""Statistics: is the fraction of reads removed as human linked to the
contaminant / human-associated bacterial load?

Run: see the header above.
"""
import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

OUT = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/human_removal_vs_contaminants")
warnings.filterwarnings("ignore")
rng = np.random.default_rng(20260930)
N_BOOT = 2000
MIN_BAC = 100            # minimum bacterial genus reads for relative-abundance metrics

d = pd.read_csv(f"{OUT}/tables/per_sample_human_removal_and_contaminants.tsv", sep="\t")
bac = pd.read_csv(f"{OUT}/tables/bracken_genus_bacteria_v2.tsv", sep="\t", index_col=0)
clist = pd.read_csv(f"{OUT}/tables/contaminant_genus_list.tsv", sep="\t")

# ------------------------------------------------------------------ covariates
d["wga"] = (d["dna_prep"] == "wga").astype(int)
d["bam"] = (d["source"] == "BAM").astype(int)
fc_n = d["flowcell"].value_counts()
d["batch"] = np.where(d["flowcell"].map(fc_n) >= 5, d["flowcell"], "other_small_fc")
d["log_depth"] = np.log10(d["human_in_pairs"])          # reads entering human removal
d["log_raw"] = np.log10(d["raw_pairs"])
d["log_bac"] = np.log10(d["bacterial_genus_pairs"] + 1)  # bacterial biomass proxy
eps = d.loc[d.human_pct_of_input > 0, "human_pct_of_input"].min() / 2
d["log_human_pct"] = np.log10(d["human_pct_of_input"] + eps)
d["tissue"] = d["tissue_name"].fillna("none")

X = "human_pct_of_input"
YS = {  # outcome: (column, needs MIN_BAC filter)
    "human_assoc_pct": True, "reagent_pct": True, "reagent_strict_pct": True, "combined_pct": True,
    "human_assoc_lr": True, "reagent_lr": True, "combined_lr": True,
    "human_assoc_pairs": False, "reagent_pairs": False, "combined_pairs": False,
    "other_bacteria_pairs": False,          # negative control: non-contaminant bacteria
    "gemykrogvirus_pairs": False, "kraken_homo_residual_pairs": False, "cockle_leak_frac": False,
}


def sub(df, y):
    s = df[[X, y, "log_depth", "log_raw", "log_bac", "wga", "bam", "tissue", "batch",
            "sample_code", "dna_prep", "flowcell", "bacterial_genus_pairs", "cockle_leak_frac"]].loc[:, lambda t: ~t.columns.duplicated()].dropna(subset=[X, y])
    if YS.get(y, True):
        s = s[s.bacterial_genus_pairs >= MIN_BAC]
    return s


def boot_rho(x, y):
    n = len(x); x = np.asarray(x); y = np.asarray(y)
    bs = []
    for _ in range(N_BOOT):
        i = rng.integers(0, n, n)
        r = stats.spearmanr(x[i], y[i])[0]
        if np.isfinite(r):
            bs.append(r)
    return np.percentile(bs, [2.5, 97.5])


def design(s, covs):
    parts = [np.ones((len(s), 1))]
    for c in covs:
        if not pd.api.types.is_numeric_dtype(s[c]):
            dm = pd.get_dummies(s[c], drop_first=True, dtype=float).values
            if dm.shape[1]:
                parts.append(dm)
        else:
            parts.append(s[[c]].values.astype(float))
    return np.hstack(parts)


def partial_spearman(s, x, y, covs):
    """Rank-based partial correlation: rank x and y, residualise on covariates, Pearson."""
    Z = design(s, covs)
    k = np.linalg.matrix_rank(Z) - 1
    rx = stats.rankdata(s[x]); ry = stats.rankdata(s[y])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = np.corrcoef(ex, ey)[0, 1]
    df_ = len(s) - 2 - k
    t = r * np.sqrt(df_ / (1 - r ** 2))
    p = 2 * stats.t.sf(abs(t), df_)
    z = np.arctanh(r); se = 1 / np.sqrt(len(s) - 3 - k)
    return r, p, np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se), k


COV_SETS = {
    "depth": ["log_depth"],
    "depth+WGA+source+tissue": ["log_depth", "wga", "bam", "tissue"],
    "depth+WGA+source+tissue+batch": ["log_depth", "wga", "bam", "tissue", "batch"],
    "…+batch+bacterial_load": ["log_depth", "wga", "bam", "tissue", "batch", "log_bac"],
    "…+batch+cockle_leak": ["log_depth", "wga", "bam", "tissue", "batch", "cockle_leak_frac"],
}

# ------------------------------------------------------------------ 1. marginal + partial correlations
rows = []
for y in YS:
    s = sub(d, y)
    rho, p = stats.spearmanr(s[X], s[y])
    tau, pt = stats.kendalltau(s[X], s[y])
    lo, hi = boot_rho(s[X].values, s[y].values)
    row = dict(outcome=y, n=len(s), spearman_rho=rho, spearman_p=p, boot_ci_lo=lo, boot_ci_hi=hi,
               kendall_tau=tau, kendall_p=pt)
    for lab, covs in COV_SETS.items():
        r, pp, clo, chi, k = partial_spearman(s, X, y, covs)
        row[f"partial[{lab}]_r"] = r
        row[f"partial[{lab}]_p"] = pp
        row[f"partial[{lab}]_ci"] = f"{clo:.3f} to {chi:.3f}"
    rows.append(row)
corr = pd.DataFrame(rows)
corr.to_csv(f"{OUT}/tables/stats_correlations.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 2. group comparisons (Mann-Whitney)
def mw(a, b):
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    rbc = 2 * u / (len(a) * len(b)) - 1     # rank-biserial (= Cliff's delta); >0: a higher
    return u, p, rbc


grows = []
for y in ["human_assoc_pct", "reagent_pct", "reagent_strict_pct", "combined_pct", "combined_lr",
          "combined_pairs"]:
    s = sub(d, y)
    med, q3 = s[X].median(), s[X].quantile(0.75)
    for split, hi_mask in [("median split", s[X] > med), ("top quartile vs rest", s[X] > q3)]:
        a, b = s.loc[hi_mask, y], s.loc[~hi_mask, y]
        u, p, r = mw(a, b)
        grows.append(dict(outcome=y, grouping=f"human removal: {split}", n_high=len(a), n_low=len(b),
                          median_high=a.median(), median_low=b.median(), U=u, p=p,
                          rank_biserial=r))
    # reverse view: do contaminant-heavy samples have more human removal?
    q3y = s[y].quantile(0.75)
    a, b = s.loc[s[y] > q3y, X], s.loc[s[y] <= q3y, X]
    u, p, r = mw(a, b)
    grows.append(dict(outcome=f"{X} (grouped by {y})", grouping=f"{y}: top quartile vs rest",
                      n_high=len(a), n_low=len(b), median_high=a.median(), median_low=b.median(),
                      U=u, p=p, rank_biserial=r))
groups = pd.DataFrame(grows)
groups.to_csv(f"{OUT}/tables/stats_group_tests.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 3. regression (log-ratio outcome)
reg_rows = []
for y in ["human_assoc_lr", "reagent_lr", "combined_lr"]:
    s = sub(d, y).copy()
    s["log_human_pct"] = np.log10(s[X] + eps)
    forms = {
        "unadjusted": f"{y} ~ log_human_pct",
        "depth+WGA+source+tissue": f"{y} ~ log_human_pct + log_depth + wga + bam + C(tissue)",
        "…+batch (fixed)": f"{y} ~ log_human_pct + log_depth + wga + bam + C(tissue) + C(batch)",
        "…+batch+bacterial_load": f"{y} ~ log_human_pct + log_depth + wga + bam + C(tissue) + C(batch) + log_bac",
    }
    s["rank_human_pct"] = stats.rankdata(s[X]) / len(s)     # 0-1 rank: robust to leverage
    lo_, hi_ = s[X].quantile([.025, .975])
    forms["…+batch, X as 0-1 rank"] = forms["…+batch (fixed)"].replace("log_human_pct", "rank_human_pct")
    forms["…+batch, X trimmed 2.5-97.5%"] = forms["…+batch (fixed)"]
    forms["…+batch+cockle_leak"] = forms["…+batch (fixed)"] + " + cockle_leak_frac"
    for lab, f in forms.items():
        data = s[(s[X] >= lo_) & (s[X] <= hi_)] if "trimmed" in lab else s
        xv = "rank_human_pct" if "rank" in lab else "log_human_pct"
        m = smf.ols(f, data=data).fit(cov_type="HC3")
        ci = m.conf_int().loc[xv]
        reg_rows.append(dict(outcome=y, model=f"OLS {lab}", n=int(m.nobs), x_term=xv,
                             beta=m.params[xv],
                             ci_lo=ci[0], ci_hi=ci[1], p=m.pvalues[xv],
                             r2=m.rsquared))
    try:
        mm = smf.mixedlm(f"{y} ~ log_human_pct + log_depth + wga + bam + C(tissue)", s,
                         groups=s["flowcell"]).fit(reml=True)
        ci = mm.conf_int().loc["log_human_pct"]
        reg_rows.append(dict(outcome=y, model="MixedLM random intercept: flowcell (73 levels)",
                             n=int(mm.nobs), x_term="log_human_pct", beta=mm.params["log_human_pct"],
                             ci_lo=ci[0], ci_hi=ci[1], p=mm.pvalues["log_human_pct"], r2=np.nan))
    except Exception as e:  # noqa
        print("mixedlm failed", y, e)
reg = pd.DataFrame(reg_rows)
reg.to_csv(f"{OUT}/tables/stats_regression.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 4. sensitivity / outliers
q1, q3 = d[X].quantile([.25, .75]); iqr = q3 - q1
out_mask = d[X] > q3 + 3 * iqr
d.loc[out_mask, ["sample_code", "dna_prep", "tissue_name", "flowcell", X]].to_csv(
    f"{OUT}/tables/human_removal_outliers.tsv", sep="\t", index=False)
subsets = {
    "all": d,
    f"no human-removal outliers (>Q3+3IQR, n={out_mask.sum()} removed)": d[~out_mask],
    "no samples with human >5% of input": d[d[X] <= 5],
    "native (non-WGA) only": d[d.wga == 0],
    "ENA FASTQ source only": d[d.bam == 0],
    "native foot only": d[(d.wga == 0) & (d.tissue == "foot")],
    "healthy only": d[d.disease_status == "healthy"],
    f"bacterial genus reads >= 1000": d[d.bacterial_genus_pairs >= 1000],
}
srows = []
for lab, dd in subsets.items():
    for y in ["human_assoc_pct", "reagent_pct", "combined_pct", "combined_lr", "combined_pairs",
              "other_bacteria_pairs"]:
        s = sub(dd, y)
        rho, p = stats.spearmanr(s[X], s[y])
        covs = ["log_depth", "wga", "bam", "tissue", "batch"]
        covs = [c for c in covs if s[c].nunique() > 1]
        r, pp, clo, chi, k = partial_spearman(s, X, y, covs)
        srows.append(dict(subset=lab, outcome=y, n=len(s), spearman_rho=rho, p=p,
                          partial_rho_depth_wga_src_tissue_batch=r, partial_p=pp))
# % of raw instead of % of input (FASTQ runs only)
for y in ["human_assoc_pct", "reagent_pct", "combined_pct", "combined_pairs", "other_bacteria_pairs"]:
    s = sub(d, y).join(d[["human_pct_of_raw"]]).dropna(subset=["human_pct_of_raw"])
    rho, p = stats.spearmanr(s["human_pct_of_raw"], s[y])
    s2 = s.assign(**{X: s["human_pct_of_raw"]})
    covs = ["log_raw", "wga", "tissue", "batch"]
    r, pp, *_ = partial_spearman(s2, X, y, covs)
    srows.append(dict(subset="X = human % of RAW reads (FASTQ runs)", outcome=y, n=len(s),
                      spearman_rho=rho, p=p, partial_rho_depth_wga_src_tissue_batch=r, partial_p=pp))
sens = pd.DataFrame(srows)
sens.to_csv(f"{OUT}/tables/stats_sensitivity.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 5. per-genus CLR correlations
keep = d.loc[d.bacterial_genus_pairs >= MIN_BAC, "sample_code"]
B = bac.loc[keep]
prev = (B > 0).mean()
B = B.loc[:, prev >= 0.10]
full = bac.loc[keep]
clr_all = np.log(full + 0.5)
clr_all = clr_all.sub(clr_all.mean(axis=1), axis=0)       # CLR over all bacterial genera
clr = clr_all[B.columns]
dd = d.set_index("sample_code").loc[keep].reset_index()
covs = ["log_depth", "wga", "bam", "tissue", "batch"]
grp = dict(zip(clist.genus, clist.group))
g_rows = []
for g in clr.columns:
    s = dd.assign(_y=clr[g].values)
    rho, p = stats.spearmanr(s[X], s["_y"])
    r, pp, *_ = partial_spearman(s, X, "_y", covs)
    g_rows.append(dict(genus=g, group=grp.get(g, "other"), prevalence=prev[g],
                       total_reads=int(full[g].sum()), spearman_rho=rho, p=p,
                       partial_rho=r, partial_p=pp))
G = pd.DataFrame(g_rows)
G["q_bh"] = multipletests(G.p, method="fdr_bh")[1]
G["partial_q_bh"] = multipletests(G.partial_p, method="fdr_bh")[1]
G = G.sort_values("p")
G.to_csv(f"{OUT}/tables/per_genus_clr_correlations.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ console summary
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print("eps for log", eps)
print(corr.iloc[:, :8].round(4).to_string())
print(corr[[c for c in corr.columns if c.endswith("_r") or c.endswith("_p")]].assign(y=corr.outcome).round(4).to_string())
print(groups.round(4).to_string())
print(reg.round(4).to_string())
print(sens.round(4).to_string())
print("outliers:", d.loc[out_mask, ["sample_code", X]].to_string())
print(f"genera tested {len(G)}; q<0.05 marginal {(G.q_bh < .05).sum()}, partial {(G.partial_q_bh < .05).sum()}")
print(G.head(25).round(4).to_string())
print(G.sort_values("partial_p").head(15).round(4).to_string())
print(G.groupby("group")[["spearman_rho", "partial_rho"]].median())
