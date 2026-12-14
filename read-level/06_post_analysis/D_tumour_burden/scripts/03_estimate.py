# ------------------------------------------------------------------------------
# 03_estimate.py
# Purpose: Cancer-DNA fraction per sample from lineage-clonal alleles
#          (memory-lean version).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && python scripts/03_estimate.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/03_estimate.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Cancer-DNA fraction per sample from lineage-clonal alleles (memory-lean version).

Panel for lineage L (CedBTN1 / CedBTN2): allele b at a position such that
  - every golden-set tumour of L (high-purity, native; Bruzos et al. 2023 Supp. Table 5)
    carries b at VAF >= 0.15, with depth 15 .. 2.5x its median depth,
  - every golden tumour of the other lineage has b < 2% (depth >= 10),
  - b has zero reads across the healthy control panel (>= 150 reads in total there).
Estimate f_L = sum(b reads) / sum(depth * v), v = mean VAF of b in the golden tumours of L.
Uncertainty: 100-kb block bootstrap (500 reps). Golden tumours get leave-one-out panels,
healthy controls leave-one-out healthy filters (their value = host-genotype floor).
Paired check (independent of v): at sites where all golden of the tumour's lineage are
>= 98% one allele X, alleles other than X seen at >= 25% in the host tissue are host alleles;
ratio of their mean VAF tumour/host = (1 - F_T)/(1 - F_N).
usage: 03_estimate.py <set> <samples.tsv> <regions.tsv>
"""
import os
import sys, numpy as np, pandas as pd
D = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/analysis_20261016/D_tumour_burden")
ROOT = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
SET, SAMP, REG = sys.argv[1:4]
S = pd.read_csv(SAMP, sep='\t').set_index('sample_code')
pub = pd.read_csv(D + '/published/published_joined.tsv', sep='\t').drop_duplicates('sample_code').set_index('sample_code')
reg = pd.read_csv(REG, sep='\t', header=None, names=['c', 's', 'e'])
L = (reg.e - reg.s + 1).values; Npos = int(L.sum())
block = np.concatenate([np.full(l, i * 1000, dtype=np.int64) + np.arange(l) // 100000 for i, l in enumerate(L)])
_, block = np.unique(block, return_inverse=True)
MINV = 0.15

def load(s):
    try: return np.load(f'{D}/work/counts/{SET}/{s}.npy')
    except FileNotFoundError:
        print('missing', s, file=sys.stderr); return None

gold = {'CedBTN1': [], 'CedBTN2': []}
for s in S.index[S.role == 'golden']:
    gold[pub.loc[s, 'nuclear_lineage']].append(s)
allgold = gold['CedBTN1'] + gold['CedBTN2']
healthy = list(S.index[S.role == 'healthy'])
G = {s: load(s) for s in allgold}; H = {s: load(s) for s in healthy}
healthy = [h for h in healthy if H[h] is not None]
assert all(G[g] is not None for g in allgold), 'golden missing'

# ---------- pass 1: superset of all (LOO) panel positions ----------
htot = np.zeros(Npos, np.int64); hcnt = np.zeros((Npos, 4), np.int64); hpos = np.zeros((Npos, 4), np.int16)
for h in healthy:
    a = H[h]; htot += a.sum(1, dtype=np.int64); hcnt += a.astype(np.int64); hpos += (a > 0)
cand = np.zeros(Npos, bool)
for lin in gold:
    other = [g for g in allgold if g not in gold[lin]]
    nok = np.zeros((Npos, 4), np.int16)
    for g in gold[lin]:
        a = G[g]; d = a.sum(1); med = np.median(d[d > 0])
        okd = (d >= 15) & (d <= 2.5 * med)
        nok += ((a >= MINV * d[:, None]) & okd[:, None])
    nbad = np.zeros((Npos, 4), np.int16)
    for g in other:
        a = G[g]; d = a.sum(1)
        nbad += ((a >= 0.02 * d[:, None]) | (d < 10)[:, None])
    m = (nok >= len(gold[lin]) - 1) & (nbad <= 1) & (hpos <= 1) & (htot >= 150)[:, None]
    cand |= m.any(1)
ci = np.where(cand)[0]
print('candidate positions', len(ci), file=sys.stderr)
Gc = {g: G[g][ci].astype(np.int32) for g in allgold}; Hc = {h: H[h][ci].astype(np.int32) for h in healthy}
Gdmed = {g: np.median(G[g].sum(1)[G[g].sum(1) > 0]) for g in allgold}
bc = block[ci]

def panel(lin, excl_gold=None, excl_h=None):
    other = [x for x in allgold if x not in gold[lin] and x != excl_gold]
    g = [x for x in gold[lin] if x != excl_gold]
    hs = [h for h in healthy if h != excl_h]
    ht = sum(Hc[h].sum(1) for h in hs); hn = sum(Hc[h] for h in hs)
    okd = np.ones(len(ci), bool); fr = []
    for x in g:
        a = Gc[x]; d = a.sum(1); okd &= (d >= 15) & (d <= 2.5 * Gdmed[x]); fr.append(a / np.maximum(d, 1)[:, None])
    fr = np.stack(fr)
    ofr = np.zeros((len(ci), 4))
    for x in other:
        a = Gc[x]; d = a.sum(1); okd &= (d >= 10); ofr = np.maximum(ofr, a / np.maximum(d, 1)[:, None])
    m = (fr.min(0) >= MINV) & (ofr < 0.02) & (hn == 0) & (ht >= 150)[:, None] & okd[:, None]
    p, X = np.nonzero(m)
    return p, X, fr.mean(0)[p, X]

rng = np.random.default_rng(7)
def est(ac, p, X, v, nboot=500):
    a = ac[p]; d = a.sum(1); x = a[np.arange(len(p)), X]
    med = np.median(d[d > 0]) if (d > 0).any() else 0
    keep = (d > 0) & (d <= 3 * max(med, 1))
    if keep.sum() == 0: return dict(f=np.nan, lo=np.nan, hi=np.nan, n_sites=0, depth=0)
    dv = d[keep] * v[keep]; x = x[keep]; b = bc[p][keep]
    ub, bi = np.unique(b, return_inverse=True); xb = np.bincount(bi, x); db = np.bincount(bi, dv)
    r = rng.integers(0, len(ub), (nboot, len(ub)))
    bs = xb[r].sum(1) / np.maximum(db[r].sum(1), 1e-9)
    return dict(f=x.sum() / dv.sum(), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5),
                n_sites=int(keep.sum()), depth=float(med))

full = {lin: panel(lin) for lin in gold}
for lin in full: print(lin, 'golden', gold[lin], 'panel sites', len(full[lin][0]), file=sys.stderr)
rows = []
for s in S.index:
    if s in allgold: ac = Gc[s]
    elif s in Hc: ac = Hc[s]
    else:
        a = load(s)
        if a is None: continue
        ac = a[ci].astype(np.int32)
    for lin in gold:
        if s in allgold: p, X, v = panel(lin, excl_gold=s); mode = 'LOO-golden'
        elif s in Hc: p, X, v = panel(lin, excl_h=s); mode = 'LOO-healthy'
        else: (p, X, v), mode = full[lin], 'full'
        r = est(ac, p, X, v); r.update(sample_code=s, panel=lin, panel_sites=len(p), panel_mode=mode); rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(f'{D}/work/{SET}_raw_estimates.tsv', sep='\t', index=False)

# ---------- paired host-allele check ----------
def fixedX(golds, minfrac=0.98, mind=15):
    ok = np.ones(Npos, bool); X = None
    for g in golds:
        a = G[g]; d = a.sum(1); mx = a.argmax(1)
        ok &= (d >= mind) & (d <= 2.5 * Gdmed[g]) & (a.max(1) >= minfrac * d)
        if X is None: X = mx
        else: ok &= (mx == X)
    return np.where(ok, X, -1)
FX = {lin: fixedX(gold[lin]) for lin in gold}
pairs = pd.read_csv(ROOT + '/results/10_pairs/pairs.tsv', sep='\t')
pc = []
for _, q in pairs.iterrows():
    t, h = q.tumour_code, q.host_code
    lin = pub.loc[t, 'nuclear_lineage'] if t in pub.index else np.nan
    lins = ['CedBTN1', 'CedBTN2'] if lin == 'Both' else ([lin] if lin in gold else [])
    if not lins:   # lineage unknown: take the panel with the larger tumour signal
        sub = out[out.sample_code == t]
        if len(sub) == 0: continue
        lins = [sub.sort_values('f').panel.iloc[-1]]
    at = G[t] if t in G else load(t); ah = load(h)
    if at is None or ah is None: continue
    X = np.full(Npos, -1)
    for ln in lins:   # co-infection: positions fixed in both lineages for the same allele
        Xl = fixedX([g for g in gold[ln] if g != t]) if t in gold[ln] else FX[ln]
        X = Xl if (X < 0).all() else np.where(X == Xl, X, -1)
    at = at.astype(np.int32); ah = ah.astype(np.int32)
    dt = at.sum(1); dh = ah.sum(1); idx = np.clip(X, 0, 3)
    hx = ah[np.arange(Npos), idx]; tx = at[np.arange(Npos), idx]
    ok = (X >= 0) & (dh >= 15) & ((dh - hx) >= 0.25 * dh) & (dt > 0) & (dh <= 3 * np.median(dh[dh > 0])) & (dt <= 3 * np.median(dt[dt > 0]))
    p = np.where(ok)[0]
    yt = (dt - tx)[p] / dt[p]; yh = (dh - hx)[p] / dh[p]
    b = block[p]; ub, bi = np.unique(b, return_inverse=True)
    st = np.bincount(bi, yt); sh = np.bincount(bi, yh)
    r = rng.integers(0, len(ub), (500, len(ub)))
    bs = st[r].sum(1) / sh[r].sum(1)
    pc.append(dict(pair_id=q.individual, tumour=t, host=h, lineage_used='+'.join(lins), tier=q.tier,
                   host_allele_sites=len(p), host_dna_ratio_T_over_N=yt.sum() / yh.sum(),
                   ratio_lo=np.percentile(bs, 2.5), ratio_hi=np.percentile(bs, 97.5)))
pd.DataFrame(pc).to_csv(f'{D}/work/{SET}_paired_check.tsv', sep='\t', index=False)
print(out.pivot(index='sample_code', columns='panel', values='f').round(4).to_string())
print(pd.DataFrame(pc).round(4).to_string())
