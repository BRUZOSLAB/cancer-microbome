# ------------------------------------------------------------------------------
# stats_np.py
# Purpose: Small numpy/stdlib statistics used by this folder (no scipy in the
#          cancer env).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/stats_np.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/stats_np.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Small numpy/stdlib statistics used by this folder (no scipy in the cancer env).

betainc: regularised incomplete beta I_x(a, b) (Numerical Recipes continued fraction).
f_cdf, t_sf2: F distribution CDF and two-sided Student t p-value built on it.
spearman: Spearman rho with the t-approximation p-value.
decontam_frequency: the frequency method of decontam (Davis et al. 2018,
  isContaminantFrequency), reimplemented line by line:
      df   <- samples with freq > 0
      lm1  <- lm(log f ~ offset(-1 * log c))   # contaminant: f proportional to 1/c
      lm0  <- lm(log f ~ 1)                    # non-contaminant: f constant
      p    <- pf(SS1/SS0, dof, dof), dof = n_present - 1
  Small p = the 1/c model fits much better = contaminant. decontam's default threshold is 0.1.
gini: Gini coefficient of a non-negative vector.
"""
import math

import numpy as np


def _betacf(a, b, x, itmax=300, eps=3e-14):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c
        c = c if abs(c) > 1e-300 else 1e-300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c
        c = c if abs(c) > 1e-300 else 1e-300
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h


def betainc(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lbt = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    bt = math.exp(lbt)
    if x < (a + 1) / (a + b + 2):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1 - x) / b


def f_cdf(f, d1, d2):
    if f <= 0:
        return 0.0
    return betainc(d1 / 2, d2 / 2, d1 * f / (d1 * f + d2))


def t_sf2(t, df):
    """two-sided p for Student t"""
    if df <= 0 or not np.isfinite(t):
        return float("nan")
    return betainc(df / 2, 0.5, df / (df + t * t))


def rankdata(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), float)
    ranks[order] = np.arange(1, len(x) + 1)
    # average ties
    xs = x[order]
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            ranks[order[i:j + 1]] = (i + j + 2) / 2
        i = j + 1
    return ranks


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n < 4:
        return float("nan"), float("nan"), n
    rx, ry = rankdata(x), rankdata(y)
    if rx.std() == 0 or ry.std() == 0:
        return float("nan"), float("nan"), n
    r = float(np.corrcoef(rx, ry)[0, 1])
    r = max(min(r, 0.999999999), -0.999999999)
    t = r * math.sqrt((n - 2) / (1 - r * r))
    return r, t_sf2(t, n - 2), n


def decontam_frequency(freq, conc):
    """returns (p, n_present, slope_free_fit). p NaN if < 2 present."""
    freq, conc = np.asarray(freq, float), np.asarray(conc, float)
    keep = (freq > 0) & (conc > 0)
    n = int(keep.sum())
    if n < 2:
        return float("nan"), n, float("nan")
    lf, lc = np.log(freq[keep]), np.log(conc[keep])
    # lm1: logf ~ offset(-logc): intercept only on (logf + logc)
    r1 = (lf + lc) - (lf + lc).mean()
    ss1 = float((r1 ** 2).sum())
    r0 = lf - lf.mean()
    ss0 = float((r0 ** 2).sum())
    dof = n - 1
    if ss0 == 0:
        return float("nan"), n, float("nan")
    p = f_cdf(ss1 / ss0, dof, dof)
    slope = float(np.polyfit(lc, lf, 1)[0]) if np.ptp(lc) > 0 else float("nan")
    return p, n, slope


def gini(v):
    v = np.sort(np.asarray(v, float))
    n = len(v)
    s = v.sum()
    if n == 0 or s == 0:
        return float("nan")
    idx = np.arange(1, n + 1)
    return float((2 * (idx * v).sum()) / (n * s) - (n + 1) / n)


def wilson(k, n, z=1.96):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)
