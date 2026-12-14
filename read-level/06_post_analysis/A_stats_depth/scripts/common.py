# ------------------------------------------------------------------------------
# common.py
# Purpose: Shared helpers for A_stats_depth (numpy only; no scipy/statsmodels
#          in the cancer env).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/A_stats_depth" && python scripts/common.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/A_stats_depth/scripts/common.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Shared helpers for A_stats_depth (numpy only; no scipy/statsmodels in the cancer env).

Read-only inputs live under ROOT; every output goes under OUT.
"""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

_MNT = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))   # login node view
ROOT = _MNT if _MNT.is_dir() else Path("/scratch/ahakimzadeh/Alicia_nature_data")  # same pool on slurm-406
OUT = ROOT / "analysis_20261016" / "A_stats_depth"
DATA = OUT / "data"
RESULTS = ROOT / "results"
KRAKEN_IN = RESULTS / "05_kraken2"
META = RESULTS / "09_tables" / "sample_metadata.tsv"
ATLAS_T = ROOT / "atlas" / "tables"

# make_atlas.py constants (copied, not imported: make_atlas.py imports its own env)
ARCO_FAMILY = "2808963"
MERGED_NAME = {2808963: "Arcobacteraceae"}
HOST_ARTEFACT = {"9606", "9605"}
TISSUES = {"foot": "foot", "mantle": "mantle", "haemolymph": "haemolymph", "none": "unassigned"}
MIN_READS, MIN_RA = 10, 0.01


def parse_kraken_genus(path: Path) -> list[tuple[int, str, int]]:
    """Genus clade counts exactly as atlas/make_atlas.py load() takes them:
    rank-G rows (not G1), Arcobacteraceae family clade standing in for its genera,
    Homo (9605/9606) excluded. Returns [(taxon_id, name, reads)]."""
    rows = []
    inside, d0 = False, 0
    with path.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            depth = len(f[5]) - len(f[5].lstrip(" "))
            if inside and depth <= d0:
                inside = False
            if f[4] == ARCO_FAMILY:
                inside, d0 = True, depth
                if int(f[1]) > 0:
                    rows.append((int(f[4]), MERGED_NAME[int(f[4])], int(f[1])))
                continue
            if inside and f[3] == "G":
                continue
            if f[3] == "G" and f[4] not in HOST_ARTEFACT and int(f[1]) > 0:
                rows.append((int(f[4]), f[5].strip(), int(f[1])))
    return rows


def wilson(k, n, z: float = 1.959963984540054):
    k = np.asarray(k, float)
    n = np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        p = k / n
        denom = 1 + z**2 / n
        centre = (p + z**2 / (2 * n)) / denom
        half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return np.clip(centre - half, 0, 1), np.clip(centre + half, 0, 1)


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p (same as statsmodels multipletests fdr_bh)."""
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def rankdata(a) -> np.ndarray:
    """Average ranks (ties share the mean rank), 1-based."""
    a = np.asarray(a, float)
    order = np.argsort(a, kind="mergesort")
    s = a[order]
    ranks = np.empty(a.size)
    i = 0
    while i < a.size:
        j = i
        while j + 1 < a.size and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def spearman(x, y) -> float:
    rx, ry = rankdata(x), rankdata(y)
    rx -= rx.mean()
    ry -= ry.mean()
    d = np.sqrt((rx**2).sum() * (ry**2).sum())
    return float((rx * ry).sum() / d) if d > 0 else float("nan")


def kendall_tau_b(x, y) -> float:
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    dx = np.sign(x[:, None] - x[None, :])
    dy = np.sign(y[:, None] - y[None, :])
    iu = np.triu_indices(x.size, 1)
    dx, dy = dx[iu], dy[iu]
    s = (dx * dy).sum()
    n1 = (dx != 0).sum()
    n2 = (dy != 0).sum()
    return float(s / np.sqrt(n1 * n2)) if n1 and n2 else float("nan")


def norm_cdf(x):
    from math import erf, sqrt
    return 0.5 * (1 + np.vectorize(erf)(np.asarray(x, float) / sqrt(2)))


def wilcoxon_signed_rank_p(d) -> float:
    """Two-sided Wilcoxon signed-rank p, zero_method='wilcox' (zeros dropped).
    Exact null distribution (dynamic programming over integer ranks) when there
    are no ties and n <= 50, else the normal approximation with tie correction
    and no continuity correction (scipy's defaults)."""
    d = np.asarray(d, float)
    d = d[d != 0]
    n = d.size
    if n == 0:
        return float("nan")
    r = rankdata(np.abs(d))
    r_plus = r[d > 0].sum()
    r_minus = r[d < 0].sum()
    t = min(r_plus, r_minus)
    ties = np.unique(np.abs(d)).size != n
    if not ties and n <= 50:
        maxs = n * (n + 1) // 2
        cnt = np.zeros(maxs + 1)
        cnt[0] = 1.0
        for k in range(1, n + 1):
            new = cnt.copy()
            new[k:] += cnt[:-k]
            cnt = new
        cdf = np.cumsum(cnt) / cnt.sum()
        p = 2 * cdf[int(t)]
        return float(min(p, 1.0))
    mn = n * (n + 1) / 4
    _, c = np.unique(r, return_counts=True)
    se = np.sqrt(n * (n + 1) * (2 * n + 1) / 24 - (c**3 - c).sum() / 48)
    z = (t - mn) / se
    return float(min(2 * norm_cdf(z), 1.0))


def load_meta() -> pd.DataFrame:
    return pd.read_csv(META, sep="\t", keep_default_na=False, na_values=[""])


def md_table(df: pd.DataFrame, floatfmt: str = ".3f") -> str:
    """Markdown table without the tabulate package."""
    def f(v):
        if isinstance(v, (float, np.floating)):
            return format(v, floatfmt)
        return str(v)
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "|".join("---" for _ in df.columns) + "|"
    body = ["| " + " | ".join(f(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return "\n".join([head, sep, *body])
