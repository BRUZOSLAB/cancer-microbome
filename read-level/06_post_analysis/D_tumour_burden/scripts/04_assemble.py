# ------------------------------------------------------------------------------
# 04_assemble.py
# Purpose: Assemble burden_estimates.tsv from published values (Bruzos et al.
#          2023) and WGS estimates. usage: 04_assemble.py <set> <outdir>
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && python scripts/04_assemble.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/04_assemble.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Assemble burden_estimates.tsv from published values (Bruzos et al. 2023) and WGS estimates.
usage: 04_assemble.py <set> <outdir>"""
import os
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROOT = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); D = ROOT + '/analysis_20261016/D_tumour_burden'
SET, OUT = sys.argv[1], sys.argv[2]
raw = pd.read_csv(f'{D}/work/{SET}_raw_estimates.tsv', sep='\t')
pc = pd.read_csv(f'{D}/work/{SET}_paired_check.tsv', sep='\t')
pub = pd.read_csv(f'{D}/published/published_joined.tsv', sep='\t').drop_duplicates('sample_code').set_index('sample_code')
S = pd.read_csv(f'{D}/meta/samples_all.tsv', sep='\t').set_index('sample_code')
meta = pd.read_csv(ROOT + '/results/09_tables/sample_metadata.tsv', sep='\t').set_index('sample_code')
L = ['CedBTN1', 'CedBTN2']
lines = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); lines.append(s)

# ---- background (host-genotype floor) from healthy native controls, leave-one-out ----
raw['prep'] = raw.sample_code.map(S.dna_prep); raw['role'] = raw.sample_code.map(S.role)
hn = raw[(raw.role == 'healthy') & (raw.prep == 'native')]; hw = raw[(raw.role == 'healthy') & (raw.prep == 'wga')]
floor = hn.groupby('panel').f.agg(['median', 'std', 'min', 'max', 'count'])
say('floor (healthy native foot, LOO):'); say(floor.round(4).to_string())
say('healthy WGA haemolymph raw f:'); say(hw.groupby('panel').f.agg(['median', 'min', 'max', 'count']).round(4).to_string())
b = floor['median']; sd = floor['std']
raw['F'] = (raw.f - raw.panel.map(b)) / (1 - raw.panel.map(b))
half = np.sqrt(((raw.hi - raw.lo) / 2) ** 2 + (1.96 * raw.panel.map(sd)) ** 2) / (1 - raw.panel.map(b))
raw['F_lo'] = raw.F - half; raw['F_hi'] = raw.F + half
thr = raw[(raw.role == 'healthy') & (raw.prep == 'native')].groupby('panel').F.max()
say('detection threshold per panel (max corrected F among healthy native):', thr.round(4).to_dict())
W = raw.pivot(index='sample_code', columns='panel', values=['F', 'F_lo', 'F_hi', 'n_sites', 'depth', 'panel_mode'])

rows = []
for s in S.index:
    if s not in W.index: continue
    det = [l for l in L if W.loc[s, ('F_lo', l)] > thr[l]]
    if det:
        F = sum(max(W.loc[s, ('F', l)], 0) for l in det)
        lo = sum(max(W.loc[s, ('F_lo', l)], 0) for l in det); hi = sum(W.loc[s, ('F_hi', l)] for l in det)
        lin = '+'.join(det)
    else:
        l = max(L, key=lambda l: W.loc[s, ('F', l)])
        F = max(W.loc[s, ('F', l)], 0); lo = 0.0; hi = max(W.loc[s, ('F_hi', l)], 0); lin = 'none detected'
    Fc = min(max(F, 0), 1); rows.append(dict(sample_code=s, wgs_dna_fraction=Fc, wgs_lo=min(max(lo, 0), Fc), wgs_hi=max(min(hi, 1), Fc), wgs_dna_fraction_unclipped=F, wgs_lineage=lin,
                     F_CedBTN1=W.loc[s, ('F', 'CedBTN1')], F_CedBTN2=W.loc[s, ('F', 'CedBTN2')],
                     panel_sites=int(W.loc[s, ('n_sites', 'CedBTN1')] + W.loc[s, ('n_sites', 'CedBTN2')]),
                     median_depth=W.loc[s, ('depth', 'CedBTN1')], panel_mode=W.loc[s, ('panel_mode', 'CedBTN1')]))
E = pd.DataFrame(rows).set_index('sample_code')

# ---- assemble per-sample table for the 101 tumour/host samples ----
T = meta[meta.disease_status != 'healthy'][['disease_status', 'tissue_name', 'dna_prep', 'individual', 'sequencing_depth_gb']].copy()
T['pair_id'] = T.index.map(pub.pair_id); T['tier'] = T.index.map(pub.tier)
T['published_purity_pct'] = T.index.map(pub.purity_pct)
T['published_stage'] = T.index.map(pub.stage); T['published_histotype'] = T.index.map(pub.histotype)
T['published_nuclear_lineage'] = T.index.map(pub.nuclear_lineage); T['published_mtDNA_lineage'] = T.index.map(pub.mt_lineage)
T['published_mtDNA_lineage2'] = T.index.map(pub.mt_lineage2); T['golden_set'] = T.index.map(pub.golden_set)
T = T.join(E, how='left')

# paired host-allele check -> independent tumour DNA fraction
pc = pc.set_index('tumour')
for t in pc.index:
    h = pc.loc[t, 'host']
    if h not in T.index or pd.isna(T.loc[h, 'wgs_dna_fraction']): continue
    FN = T.loc[h, 'wgs_dna_fraction']
    T.loc[t, 'paired_check_dna_fraction'] = 1 - pc.loc[t, 'host_dna_ratio_T_over_N'] * (1 - FN)
    T.loc[t, 'paired_check_lo'] = 1 - pc.loc[t, 'ratio_hi'] * (1 - FN)
    T.loc[t, 'paired_check_hi'] = 1 - pc.loc[t, 'ratio_lo'] * (1 - FN)
    T.loc[t, 'paired_check_sites'] = pc.loc[t, 'host_allele_sites']

# ---- calibration WGS DNA fraction -> cytology cell fraction (logit shift, k) ----
def logit(x): x = np.clip(x, 1e-3, 1 - 1e-3); return np.log(x / (1 - x))
tu = T[T.disease_status == 'tumor']
cal = tu[(tu.published_purity_pct >= 5) & (tu.published_purity_pct <= 99.5) & (tu.wgs_dna_fraction > 0.01) & (tu.wgs_dna_fraction < 0.995)]
K = {}
for name, g in [('all', cal), ('native', cal[cal.dna_prep == 'native']), ('wga', cal[cal.dna_prep == 'wga'])]:
    if len(g) >= 3:
        dl = logit(g.wgs_dna_fraction) - logit(g.published_purity_pct / 100)
        K[name] = (np.exp(dl.mean()), np.exp(dl.mean() - 1.96 * dl.std(ddof=1) / np.sqrt(len(g))), np.exp(dl.mean() + 1.96 * dl.std(ddof=1) / np.sqrt(len(g))), len(g), dl.std(ddof=1))
for k, v in K.items(): say(f'calibration k[{k}] = {v[0]:.3f} (95% CI {v[1]:.3f}-{v[2]:.3f}), n={v[3]}, SD(logit diff)={v[4]:.2f}')
if len(cal) >= 3:
    r = np.corrcoef(cal.wgs_dna_fraction, cal.published_purity_pct / 100)[0, 1]
    say(f'Pearson r (WGS DNA fraction vs published cytology purity), n={len(cal)}: {r:.3f}')
    sdl = K['all'][4]
def tocell(F, k):
    F = np.clip(F, 0, 1); return F / (F + k * (1 - F))
kk = K.get('all', (1, 1, 1, 0, 0))[0]
T['wgs_cell_fraction_calibrated'] = tocell(T.wgs_dna_fraction, kk)
# prediction interval: bootstrap CI ends converted + calibration scatter (SD of logit difference)
lc = logit(T['wgs_cell_fraction_calibrated'].clip(1e-3, 1 - 1e-3))
T['wgs_cell_lo'] = np.where(T.wgs_dna_fraction > 0, 1 / (1 + np.exp(-(lc - 1.96 * K.get('all', (0, 0, 0, 0, 0))[4]))), 0)
T['wgs_cell_hi'] = 1 / (1 + np.exp(-(lc + 1.96 * K.get('all', (0, 0, 0, 0, 0))[4])))
T['wgs_cell_lo'] = np.minimum(T.wgs_cell_lo, tocell(T.wgs_lo, kk)); T['wgs_cell_hi'] = np.maximum(T.wgs_cell_hi, tocell(T.wgs_hi.clip(0, 1), kk))

# ---- primary burden ----
pubsrc = 'Bruzos et al. 2023 Nat Cancer, Supp. Table 5 (= Supp. Table 2), haemocyte cytology, 500 cells'
wgs_m = ('WGS: lineage-clonal allele fraction on 19 x 1 Mb of the ENA-submitted cockle V1.2 BAMs '
         '(samtools mpileup, numpy), floor-corrected')
for s in T.index:
    r = T.loc[s]
    if r.disease_status == 'tumor' and pd.notna(r.published_purity_pct):
        T.loc[s, ['burden_estimate', 'burden_lo', 'burden_hi']] = [r.published_purity_pct / 100, max(0, r.published_purity_pct / 100 - 1.96 * np.sqrt(max(r.published_purity_pct / 100 * (1 - r.published_purity_pct / 100), 0.25 / 500) / 500)), min(1, r.published_purity_pct / 100 + 1.96 * np.sqrt(max(r.published_purity_pct / 100 * (1 - r.published_purity_pct / 100), 0.25 / 500) / 500))]
        T.loc[s, 'burden_unit'] = 'neoplastic cell fraction'; T.loc[s, 'method'] = 'cytology (published); CI binomial n=500'; T.loc[s, 'source'] = pubsrc
    elif r.disease_status == 'tumor' and pd.notna(r.wgs_dna_fraction):
        T.loc[s, ['burden_estimate', 'burden_lo', 'burden_hi']] = [r.wgs_cell_fraction_calibrated, r.wgs_cell_lo, r.wgs_cell_hi]
        T.loc[s, 'burden_unit'] = 'neoplastic cell fraction (calibrated)'; T.loc[s, 'method'] = wgs_m + '; calibrated to cytology scale (k)'; T.loc[s, 'source'] = 'this analysis'
    elif pd.notna(r.wgs_dna_fraction):
        T.loc[s, ['burden_estimate', 'burden_lo', 'burden_hi']] = [r.wgs_dna_fraction, r.wgs_lo, r.wgs_hi]
        T.loc[s, 'burden_unit'] = 'cancer DNA fraction'; T.loc[s, 'method'] = wgs_m; T.loc[s, 'source'] = 'this analysis'
T['estimator_disagreement'] = np.where((T.paired_check_dna_fraction - T.wgs_dna_fraction).abs() > 0.15, 'panel vs paired check differ >0.15', '')
T['wga_flag'] = np.where(T.dna_prep == 'wga', 'WGA: allele fractions may be distorted', '')
T.index.name = 'sample_code'
cols = ['disease_status', 'tissue_name', 'dna_prep', 'pair_id', 'tier', 'burden_estimate', 'burden_lo', 'burden_hi', 'burden_unit', 'method', 'source',
        'published_purity_pct', 'published_stage', 'published_histotype', 'published_nuclear_lineage', 'published_mtDNA_lineage', 'published_mtDNA_lineage2', 'golden_set',
        'wgs_dna_fraction', 'wgs_lo', 'wgs_hi', 'wgs_lineage', 'F_CedBTN1', 'F_CedBTN2', 'wgs_cell_fraction_calibrated', 'wgs_cell_lo', 'wgs_cell_hi',
        'paired_check_dna_fraction', 'paired_check_lo', 'paired_check_hi', 'paired_check_sites', 'estimator_disagreement', 'wgs_dna_fraction_unclipped', 'panel_sites', 'median_depth', 'panel_mode', 'wga_flag', 'sequencing_depth_gb']
T = T.rename(columns={'tissue_name': 'tissue'}); cols[1] = 'tissue'
T[cols].round(4).to_csv(f'{OUT}/burden_estimates.tsv', sep='\t')
E.round(4).to_csv(f'{OUT}/wgs_estimates_all_samples.tsv', sep='\t')  # includes golden + healthy controls

# ---- summaries ----
tu = T[T.disease_status == 'tumor']; ho = T[T.disease_status != 'tumor']
def q(x): x = x.dropna(); return f'n={len(x)} median={x.median():.3f} IQR={x.quantile(.25):.3f}-{x.quantile(.75):.3f} range={x.min():.3f}-{x.max():.3f}'
say('Tumour burden_estimate (primary):', q(tu.burden_estimate))
for p_, g in tu.groupby('dna_prep'): say(f'  tumour {p_}:', q(g.burden_estimate))
say('Tumour WGS DNA fraction:', q(tu.wgs_dna_fraction))
say('Host tissue cancer DNA fraction:', q(ho.wgs_dna_fraction))
for p_, g in ho.groupby(['tissue', 'dna_prep']): say(f'  host {p_}:', q(g.wgs_dna_fraction))
say('Host tissue > detection threshold (lineage detected):', int((ho.wgs_lineage.notna() & (ho.wgs_lineage != 'none detected')).sum()), 'of', int(ho.wgs_dna_fraction.notna().sum()))
x = tu.dropna(subset=['paired_check_dna_fraction', 'wgs_dna_fraction'])
if len(x):
    say(f'Panel vs paired host-allele check, n={len(x)}: r={np.corrcoef(x.wgs_dna_fraction, x.paired_check_dna_fraction)[0,1]:.3f}, median diff(panel-check)={(x.wgs_dna_fraction-x.paired_check_dna_fraction).median():.3f}')
y = tu.dropna(subset=['published_nuclear_lineage', 'wgs_lineage'])
if len(y):
    conc = (y.published_nuclear_lineage.replace({'Both': 'CedBTN1+CedBTN2'}) == y.wgs_lineage)
    say(f'Lineage concordance WGS vs published (n={len(y)}): {conc.sum()}/{len(y)}; discordant: ' + ', '.join(f'{i}({a}->{b})' for i, a, b in zip(y.index[~conc], y.published_nuclear_lineage[~conc], y.wgs_lineage[~conc])))
hh = tu.dropna(subset=['published_histotype', 'wgs_lineage'])
exp = hh.published_histotype.map({'A': 'CedBTN1', 'B': 'CedBTN2', 'A+B': 'CedBTN1+CedBTN2'})
say(f'Histotype (A->CedBTN1, B->CedBTN2) vs WGS lineage, n={len(hh)}: {(exp == hh.wgs_lineage).sum()} concordant; discordant: ' + ', '.join(f'{i}({a}->{b})' for i, a, b in zip(hh.index[exp != hh.wgs_lineage], hh.published_histotype[exp != hh.wgs_lineage], hh.wgs_lineage[exp != hh.wgs_lineage])))
nl = tu[tu.published_nuclear_lineage.isna()]
say('WGS lineage for tumours without published lineage: ' + ', '.join(f'{i}={l}' for i, l in zip(nl.index, nl.wgs_lineage)))
say('Estimator disagreement (>0.15) in tumours: ' + ', '.join(tu.index[tu.estimator_disagreement != '']))
open(f'{OUT}/burden_summary.txt', 'w').write('\n'.join(lines) + '\n')

# ---- figures ----
C1, C2, INK, MUTED = '#2a78d6', '#eb6834', '#0b0b0b', '#52514e'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.spines.top': False, 'axes.spines.right': False, 'figure.facecolor': '#fcfcfb', 'axes.facecolor': '#fcfcfb'})
fig, ax = plt.subplots(1, 3, figsize=(12, 4))
rng = np.random.default_rng(0)
groups = [('Tumour\n(primary)', tu, 'burden_estimate'), ('Tumour\nWGS DNA frac.', tu, 'wgs_dna_fraction'), ('Host tissue\nWGS DNA frac.', ho, 'wgs_dna_fraction')]
for i, (lab, g, c) in enumerate(groups):
    for pp, col in [('native', C1), ('wga', C2)]:
        v = g[g.dna_prep == pp][c].dropna()
        ax[0].scatter(i + rng.uniform(-.18, .18, len(v)) + (-.2 if pp == 'native' else .2), v, s=22, color=col, edgecolor='#fcfcfb', linewidth=1, label=pp if i == 0 else None)
ax[0].set_xticks(range(3)); ax[0].set_xticklabels([g[0] for g in groups]); ax[0].set_ylabel('fraction'); ax[0].set_ylim(-0.03, 1.08)
ax[0].legend(frameon=False, title='DNA prep'); ax[0].set_title('Burden distribution', loc='left', color=INK)
g = tu.dropna(subset=['published_purity_pct', 'wgs_dna_fraction'])
for pp, col in [('native', C1), ('wga', C2)]:
    v = g[g.dna_prep == pp]; ax[1].scatter(v.published_purity_pct / 100, v.wgs_dna_fraction, s=22, color=col, edgecolor='#fcfcfb', linewidth=1, label=pp)
xx = np.linspace(0.001, 0.999, 200); ax[1].plot(xx, xx, color=MUTED, lw=1, ls=':', label='y = x')
ax[1].plot(xx, xx * kk / (xx * kk + 1 - xx), color=INK, lw=1.5, label=f'fit, k = {kk:.2f}')
ax[1].set_xlabel('published cytology purity'); ax[1].set_ylabel('WGS cancer DNA fraction'); ax[1].legend(frameon=False)
ax[1].set_title('WGS vs published purity (tumours)', loc='left', color=INK)
g = tu.dropna(subset=['paired_check_dna_fraction', 'wgs_dna_fraction'])
for pp, col in [('native', C1), ('wga', C2)]:
    v = g[g.dna_prep == pp]; ax[2].scatter(v.paired_check_dna_fraction, v.wgs_dna_fraction, s=22, color=col, edgecolor='#fcfcfb', linewidth=1, label=pp)
ax[2].plot([0, 1], [0, 1], color=MUTED, lw=1, ls=':'); ax[2].set_xlabel('paired host-allele check'); ax[2].set_ylabel('lineage-panel estimate')
ax[2].set_title('Two WGS estimators (paired tumours)', loc='left', color=INK); ax[2].legend(frameon=False)
fig.tight_layout(); fig.savefig(f'{OUT}/burden_figure.png', dpi=150)
print('written', OUT)
