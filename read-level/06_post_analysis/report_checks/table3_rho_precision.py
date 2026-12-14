#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# table3_rho_precision.py
# Purpose: Full-precision rho and shuffled 2.5% quantile for the Table 3 genera
#          of the report (same rule and seeds as
#          H_talk/make_fig_foot_status.py), written to
#          table3_rho_precision.tsv. Also recomputes the six Table 10 Fisher
#          tests with NumPy (two-sided, SciPy's definition) to show they match
#          SciPy 1.10.1.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/report_checks" && python table3_rho_precision.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/report_checks/table3_rho_precision.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Full-precision rho and shuffled 2.5% quantile for the Table 3 genera of the report (same rule and seeds as
H_talk/make_fig_foot_status.py), written to table3_rho_precision.tsv. Also recomputes the six Table 10 Fisher tests
with NumPy (two-sided, SciPy's definition) to show they match SciPy 1.10.1."""
import math, sys
from pathlib import Path
import numpy as np, pandas as pd
H = Path(__file__).resolve().parent.parent / "H_talk"; C = H.parent / "C_contam_misassign"
sys.path.insert(0, str(C / "scripts")); import stats_np as S  # noqa: E402
g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
s = s[(s.tissue == "healthy_foot") & (s.N_merged > 0)]
N = s.N_merged.to_numpy(int)
load = pd.read_csv(H / "library_totals.tsv", sep="\t").set_index("sample_code").load_true.reindex(s.index).to_numpy(float)
g = g[g.sample_code.isin(s.index)]
by = {k: x.set_index("sample_code").merged_reads for k, x in g.groupby("taxon_id")}
def rho(r):
    k = r >= 5
    return np.nan if k.sum() < 10 else S.spearman(np.log(r[k] / N[k]), np.log(load[k]))[0]
cc = pd.read_csv(H / "contamination_categories.tsv", sep="\t").set_index("taxon_name")
names = sys.argv[1].split(",")
rows = []
for name in names:
    tid = int(cc.loc[name, "taxon_id"]); rng = np.random.default_rng(20261031 + tid)
    r = by[tid].reindex(s.index).fillna(0).to_numpy(int); share = np.clip(r / N, 0, 1)
    obs = rho(r)
    nl = np.array([rho(rng.binomial(N, rng.permutation(share))) for _ in range(2000)])
    rows.append(dict(genus=name, rho=obs, null_lo=np.nanquantile(nl, .025), n_ge5=int((r >= 5).sum())))
pd.DataFrame(rows).to_csv(Path(__file__).with_suffix(".tsv"), sep="\t", index=False, float_format="%.6f")
def fisher2(a, b, c, d):
    lc = lambda n, k: math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    r1, c1, n = a + b, a + c, a + b + c + d
    ks = np.arange(max(0, c1 - (n - r1)), min(r1, c1) + 1)
    p = np.exp([lc(c1, k) + lc(n - c1, r1 - k) - lc(n, r1) for k in ks]); po = p[ks == a][0]
    return min(1.0, p[p <= po * (1 + 1e-7)].sum())
for gname, h, k in [("Acinetobacter", 247, 9), ("Stenotrophomonas", 199, 9), ("Psychrobacter", 119, 7), ("Vibrio", 295, 10),
                    ("Endozoicomonas", 187, 8), ("Cutibacterium", 216, 14)]:
    print("Fisher", gname, round(fisher2(h, 438 - h, k, 16 - k), 4))
