#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# figure_audit.py
# Purpose: independent audit of the talk figures (31 Oct 2026).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python audit_figures/figure_audit.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/figure_audit.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""figure_audit.py - independent audit of the talk figures (31 Oct 2026).

Recomputes every plotted number from the base tables with new code (no import from the figure scripts
or stats_np), then tests alternative explanations for the headline claims: country mix, flowcell,
sequencing depth, pseudocount choice, and co-occurrence of the reagent-list genera.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
A = HERE.parent.parent
ROOT = A.parent
C = A / "C_contam_misassign"
pd.set_option("display.width", 220, "display.max_columns", 40, "display.max_rows", 200)
rng = np.random.default_rng(20261031)

g = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t")
s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t").set_index("sample_code")
atlas = pd.read_csv(ROOT / "atlas/tables/atlas_genus.tsv", sep="\t")
flagged = pd.read_csv(C / "atlas_genus_flagged.tsv", sep="\t", keep_default_na=False)
K3 = ["Acinetobacter", "Stenotrophomonas", "Psychrobacter"]


def head(t):
    print(f"\n{'=' * 8} {t} {'=' * 8}", flush=True)


def wilson(k, n, z=1.959964):
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def spear(x, y):
    x, y = pd.Series(np.asarray(x, float)).rank().to_numpy(), pd.Series(np.asarray(y, float)).rank().to_numpy()
    return float(np.corrcoef(x, y)[0, 1])


def reads(name, col="merged_reads"):
    x = g[g.taxon_name == name].set_index("sample_code")[col]
    return x.reindex(s.index).fillna(0)


def det(name):
    x = g[g.taxon_name == name].set_index("sample_code").detected.astype(bool)
    return x.reindex(s.index).fillna(False).astype(bool)


head("A. cohort counts")
print(s.groupby(["group", "tissue_name", "dna_prep"], dropna=False).size().to_string())
print("total", len(s))
hf = s[s.tissue == "healthy_foot"]
print("healthy foot", len(hf), hf.dna_prep.value_counts().to_dict())
print("foot medians: N_kraken", hf.N_kraken.median(), "N_merged", hf.N_merged.median(), "load_per_M", round(hf.load_per_M_raw.median(), 1),
      "nonhost_pairs", hf.nonhost_pairs.median(), "raw_pairs", hf.raw_pairs.median())

head("B. foot atlas: every row recomputed from genus_counts_long")
d = g[g.sample_code.isin(hf.index) & g.detected.astype(bool)]
det_n = d.groupby("taxon_id").sample_code.nunique()
foot = atlas[atlas.tissue == "foot"].copy()
foot["re_n"] = foot.taxon_id.map(det_n).fillna(0).astype(int)
bad = foot[foot.re_n != foot.n_detected]
print("foot rows", len(foot), "count mismatches", len(bad))
print(bad[["taxon_name", "n_detected", "re_n"]].head(20).to_string())
lo, hi = wilson(foot.n_detected.to_numpy(float), foot.n_samples.to_numpy(float))
print("max abs Wilson difference vs table:", round(float(np.nanmax(np.abs(lo - foot.prevalence_ci95_low))), 6), round(float(np.nanmax(np.abs(hi - foot.prevalence_ci95_high))), 6))
mr = g[g.sample_code.isin(hf.index)].groupby("taxon_id").merged_rel.sum() / len(hf)
foot["re_mean"] = foot.taxon_id.map(mr)
print("max abs mean-rel difference:", float((foot.re_mean - foot.mean_rel_abundance).abs().max()))
foot["mdiff"] = foot.re_mean - foot.mean_rel_abundance
print(foot.reindex(foot.mdiff.abs().sort_values(ascending=False).index)[["taxon_name", "n_detected", "mean_rel_abundance", "re_mean", "mdiff"]].head(10).round(5).to_string(index=False))
top = foot.sort_values("n_detected", ascending=False).head(25)
ff = flagged[flagged.tissue == "foot"].set_index("taxon_id")
top = top.assign(flags2=top.taxon_id.map(ff["flags"]), risk=top.taxon_id.map(ff.contamination_risk),
                 blast_ok=top.taxon_id.map(ff.n_blast_approved), kaiju=top.taxon_id.map(ff.share_reads_kaiju),
                 tags=top.taxon_id.map(ff.contamination_evidence).astype(str).str[:40])
print(top[["taxon_name", "n_detected", "prevalence", "class", "flags2", "risk", "blast_ok", "kaiju"]].round(3).to_string(index=False))
top[["taxon_id", "taxon_name", "n_detected", "prevalence", "prevalence_ci95_low", "prevalence_ci95_high", "mean_rel_abundance", "flags2", "risk", "blast_ok", "kaiju"]].to_csv(HERE / "foot_top25.tsv", sep="\t", index=False)

head("C. dilution, native samples, own ranks")
nat = s[(s.dna_prep == "native") & (s.N_merged > 0)]
x = g[g.sample_code.isin(nat.index)].copy()
x["chk"] = x.merged_reads / x.sample_code.map(nat.N_merged)
print("max abs (merged_rel - reads/N):", float((x.chk - x.merged_rel).abs().max()))
print("load check, max rel error:", float(((nat.N_merged / nat.raw_pairs * 1e6) / nat.load_per_M_raw - 1).abs().max()))
for nm in ["Cutibacterium", "Vibrio", "Staphylococcus", "Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter"]:
    r = reads(nm).reindex(nat.index).to_numpy()
    for m in (1, 5):
        k = r >= m
        print(f"{nm:18s} >={m}: rho {spear(np.log(r[k] / nat.N_merged[k]), np.log(nat.load_per_M_raw[k])):.3f} n {k.sum()}")
print("tissues in the native set:", nat.tissue.value_counts().to_dict())
foot_nat = nat[nat.tissue == "healthy_foot"]
for nm in ["Cutibacterium", "Vibrio"]:
    r = reads(nm).reindex(foot_nat.index).to_numpy()
    k = r >= 5
    print(f"healthy foot only, {nm}: rho {spear(np.log(r[k] / foot_nat.N_merged[k]), np.log(foot_nat.load_per_M_raw[k])):.3f} n {k.sum()}")

head("D. tissue-vs-cancer groups recomputed")


def grp(r):
    if r.tissue == "healthy_foot":
        return "healthy_foot_native"
    if r.group == "tumour":
        return f"tumour_haemolymph_{r.dna_prep}"
    if r.group == "healthy" and r.tissue_name == "haemolymph":
        return "healthy_haemolymph_wga"
    if r.group == "healthy":
        return "other_healthy"
    return f"host_tissue_{r.dna_prep}"


s["fig_group"] = s.apply(grp, axis=1)
print(s.fig_group.value_counts().to_string())
fig = pd.read_csv(HERE.parent / "figures/tissue_vs_cancer_detection.tsv", sep="\t")
rows = []
for nm in K3:
    dd = det(nm)
    for key, ss in s.groupby("fig_group"):
        k, n = int(dd[ss.index].sum()), len(ss)
        a, b = wilson(k, n)
        rows.append(dict(genus=nm, group=key, k=k, n=n, pct=k / n * 100, lo=a * 100, hi=b * 100))
rec = pd.DataFrame(rows)
m = rec.merge(fig, on=["genus", "group"], how="inner")
print("figure rows", len(fig), "matched", len(m), "k mismatches", int((m.k != m.k_detected).sum()),
      "max pct diff", round(float((m.pct - m.prevalence_pct).abs().max()), 3))
print(rec.pivot(index="group", columns="genus", values="k").to_string())
print("\ncountry mix per group")
print(pd.crosstab(s.fig_group, s.country_name).to_string())
print("\nlocation of healthy haemolymph:", s[s.fig_group == "healthy_haemolymph_wga"][["location_name", "sampling_year", "flowcell"]].value_counts().to_dict())
print("\nsame-country view (k/n), country with >= 4 tumours")
for ctry in s[s.group == "tumour"].country_name.value_counts().loc[lambda v: v >= 4].index:
    ss = s[s.country_name == ctry]
    print(ctry)
    for nm in K3:
        dd = det(nm)
        print("  ", nm, {k: f"{int(dd[v.index].sum())}/{len(v)}" for k, v in ss.groupby("fig_group") if k != "other_healthy"})
print("\nexpected healthy-foot prevalence given each group's country mix (direct standardisation)")
for nm in K3:
    dd = det(nm)
    fp = dd[hf.index].groupby(hf.country_name).mean()
    print(nm, {key: f"obs {dd[ss.index].mean() * 100:.0f}% exp {ss.country_name.map(fp).mean() * 100:.0f}%" for key, ss in s.groupby("fig_group") if key != "other_healthy"})
print("\ndepth: N_merged medians by group", s.groupby("fig_group").N_merged.median().round(0).to_dict())
print("\nrarefied detection (merged reads thinned to T; rule >= 10 reads and >= 1%; 200 draws; samples with N >= T)")
for T in (1000, 3000):
    out = {}
    for nm in K3:
        r = reads(nm)
        for key, ss in s.groupby("fig_group"):
            if key == "other_healthy":
                continue
            ss = ss[ss.N_merged >= T]
            if not len(ss):
                continue
            p = np.minimum(T / ss.N_merged.to_numpy(float), 1.0)
            c = r[ss.index].to_numpy(int)
            hits = [(rng.binomial(c, p) >= max(10, .01 * T)).mean() for _ in range(200)]
            out.setdefault(key, {"n": len(ss)})[nm] = round(float(np.mean(hits)) * 100, 1)
    print(f"T={T}")
    print(pd.DataFrame(out).T.to_string())

head("E. paired test rebuilt from raw Bracken counts")
pairs = pd.read_csv(A / "A_stats_depth/paired_all_tiers/pairs_with_caveats.tsv", sep="\t")
cm = pd.read_csv(A / "A_stats_depth/paired_all_tiers/clr_matrix_all38_bracken_genus.tsv", sep="\t").set_index("sample_code")
ids = [c for c in cm.columns if c != "role"]
print("pairs", len(pairs), "tiers", pairs.tier.value_counts().sort_index().to_dict(), "taxa in CLR", len(ids))
codes = list(pairs.tumour_code) + list(pairs.host_code)
tb = {}
for c in codes:
    t = pd.read_csv(ROOT / f"results/06_bracken/{c}.bracken.genus.tsv", sep="\t")
    tb[c] = t.set_index(t.taxonomy_id.astype(str)).new_est_reads
B = pd.DataFrame(tb).fillna(0).T
W = B.reindex(columns=ids).fillna(0).to_numpy(float)
W = pd.DataFrame(W, index=B.index, columns=ids)


def clr(w, pc):
    v = np.log(w.to_numpy() + pc)
    return pd.DataFrame(v - v.mean(1, keepdims=True), index=w.index, columns=w.columns)


chk = clr(W, 0.5)
print("max abs difference vs saved CLR matrix:", float((chk.loc[cm.index, ids] - cm[ids].astype(float)).abs().max().max()))
TID = {"Acinetobacter": "469", "Stenotrophomonas": "40323", "Psychrobacter": "497"}
DES = {"all38": [1, 2, 3, 4], "tiers123": [1, 2, 3], "tiers12": [1, 2], "tier1": [1]}


def signflip(d, b=200000):
    obs = abs(d.sum())
    n = len(d)
    if n <= 20:
        sg = ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1) * 2 - 1
        return float((np.abs(sg @ d) >= obs - 1e-12).mean())
    hits = 0
    for i in range(0, b, 20000):
        sg = rng.integers(0, 2, (20000, n)) * 2 - 1
        hits += int((np.abs(sg @ d) >= obs - 1e-12).sum())
    return (hits + 1) / (b + 1)


pr = pd.read_csv(A / "A_stats_depth/paired_all_tiers/paired_results_bracken_genus.tsv", sep="\t")
print("design ids in file:", pr.design.unique().tolist())
rows = []
for nm, tid in TID.items():
    for dn, ts in DES.items():
        p = pairs[pairs.tier.isin(ts)]
        for pc in (0.1, 0.5, 1.0, 5.0):
            cl = clr(W, pc)
            dv = (cl.loc[p.tumour_code, tid].to_numpy() - cl.loc[p.host_code, tid].to_numpy())
            rows.append(dict(genus=nm, design=dn, n=len(p), pc=pc, mean=dv.mean(), median=np.median(dv),
                             fold_median=1 / np.exp(np.median(dv)), fold_mean=1 / np.exp(dv.mean()), lower=int((dv < 0).sum()), higher=int((dv > 0).sum()),
                             p=signflip(dv) if pc == 0.5 else np.nan))
res = pd.DataFrame(rows)
res.to_csv(HERE / "paired_rebuilt.tsv", sep="\t", index=False, float_format="%.5g")
print(res[res.pc == 0.5].round(4).to_string(index=False))
print("\npseudocount sensitivity, fold (median), all38")
print(res[res.design == "all38"].pivot(index="genus", columns="pc", values="fold_median").round(1).to_string())
print("\nzero counts in the 38 pairs (tumour zero / host zero / both zero)")
for nm, tid in TID.items():
    t, h = W.loc[pairs.tumour_code, tid].to_numpy(), W.loc[pairs.host_code, tid].to_numpy()
    print(nm, int((t == 0).sum()), int((h == 0).sum()), int(((t == 0) & (h == 0)).sum()))
print("\nother scales, all38 (median fold host / tumour; pairs lower in tumour)")
for nm, tid in TID.items():
    t, h = W.loc[pairs.tumour_code, tid].to_numpy(), W.loc[pairs.host_code, tid].to_numpy()
    tt, ht = B.loc[pairs.tumour_code].sum(1).to_numpy(), B.loc[pairs.host_code].sum(1).to_numpy()
    rt, rh = s.raw_pairs[pairs.tumour_code].to_numpy(float), s.raw_pairs[pairs.host_code].to_numpy(float)
    sh = np.log((t + .5) / tt) - np.log((h + .5) / ht)
    lo_ = np.log((t + .5) / rt) - np.log((h + .5) / rh)
    print(f"{nm}: share fold {1 / np.exp(np.median(sh)):.1f} lower {int((sh < 0).sum())}, p {signflip(sh):.2g}; reads per sequenced pair fold {1 / np.exp(np.median(lo_)):.1f} lower {int((lo_ < 0).sum())}, p {signflip(lo_):.2g}")
tot = np.log(B.loc[pairs.tumour_code].sum(1).to_numpy() / s.raw_pairs[pairs.tumour_code].to_numpy()) - np.log(B.loc[pairs.host_code].sum(1).to_numpy() / s.raw_pairs[pairs.host_code].to_numpy())
print(f"all microbial reads per sequenced pair, tumour vs host: median fold {1 / np.exp(np.median(tot)):.2f}, lower in {int((tot < 0).sum())}/38")
print("\nCLR with the three skin genera dropped from the reference set (all38)")
skin = [c for c in ids if c not in ("1279", "1912216", "1716")]
cl = clr(W[skin], 0.5)
for nm, tid in TID.items():
    dv = cl.loc[pairs.tumour_code, tid].to_numpy() - cl.loc[pairs.host_code, tid].to_numpy()
    print(f"{nm}: fold {1 / np.exp(np.median(dv)):.1f} lower {int((dv < 0).sum())} p {signflip(dv):.2g}")
fc_t, fc_h = s.flowcell[pairs.tumour_code].to_numpy(), s.flowcell[pairs.host_code].to_numpy()
same = fc_t == fc_h
print(f"\npairs on the same flowcell: {int(same.sum())}/38; tiers among them {pairs.tier[same].value_counts().sort_index().to_dict()}")
cl = clr(W, .5)
for nm, tid in TID.items():
    dv = cl.loc[pairs.tumour_code, tid].to_numpy() - cl.loc[pairs.host_code, tid].to_numpy()
    print(f"same-flowcell {nm}: fold {1 / np.exp(np.median(dv[same])):.1f} lower {int((dv[same] < 0).sum())}/{int(same.sum())} p {signflip(dv[same]):.3g}")
    nd = (pairs.tier.isin([1, 2, 3]).to_numpy()) & same
    print(f"   same flowcell and tiers 1-3: lower {int((dv[nd] < 0).sum())}/{int(nd.sum())}")
print("\ncountries in pairs:", pairs.country.value_counts().to_dict())
print("host tissue:", pairs.host_tissue_name.value_counts().to_dict())
for tname, p in pairs.groupby("host_tissue_name"):
    if len(p) >= 4:
        for nm, tid in TID.items():
            dv = cl.loc[p.tumour_code, tid].to_numpy() - cl.loc[p.host_code, tid].to_numpy()
            print(f"host={tname} n={len(p)} {nm}: fold {1 / np.exp(np.median(dv)):.1f} lower {int((dv < 0).sum())}")

head("F. co-occurrence in native healthy foot")
G = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter", "Vibrio", "Endozoicomonas", "Shewanella",
     "Pseudoalteromonas", "Sulfitobacter", "Tenacibaculum", "Cutibacterium", "Staphylococcus"]
fn = hf[hf.dna_prep == "native"]
cell = (fn.location_name.astype(str) + "|" + fn.sampling_year.astype(str))
print("foot samples", len(fn), "site-year cells", cell.nunique(), "cells >= 5:", int((cell.value_counts() >= 5).sum()))
Dm = pd.DataFrame({n: det(n)[fn.index].astype(float) for n in G})
Ab = pd.DataFrame({n: np.log((reads(n)[fn.index] + .5) / fn.raw_pairs * 1e6) for n in G})
ll = np.log(fn.load_per_M_raw)


def resid(df):
    r = df.sub(df.groupby(cell).transform("mean"))
    return r


Rd = resid(Dm)
print("\nraw detection correlation (phi)")
print(Dm.corr().round(2).to_string())
print("\nwithin site-year detection correlation")
print(Rd.corr().round(2).to_string())
Ra = resid(Ab)
lr = ll - ll.groupby(cell).transform("mean")
Ra2 = Ra.apply(lambda c: c - lr * (c @ lr) / (lr @ lr))
print("\nwithin site-year, abundance (reads per M, load removed) rank correlation")
print(Ra2.rank().corr().round(2).to_string())
print("\nselected pairs: observed within-cell r and permutation p (shuffle inside site-year, 5000)")
gr = [np.flatnonzero((cell == c).to_numpy()) for c in cell.unique()]
for a, b in [("Acinetobacter", "Pseudomonas"), ("Acinetobacter", "Stenotrophomonas"), ("Pseudomonas", "Stenotrophomonas"),
             ("Acinetobacter", "Psychrobacter"), ("Acinetobacter", "Vibrio"), ("Vibrio", "Shewanella"), ("Vibrio", "Pseudoalteromonas"),
             ("Acinetobacter", "Cutibacterium"), ("Cutibacterium", "Staphylococcus"), ("Acinetobacter", "Endozoicomonas")]:
    u, v = Rd[a].to_numpy(), Rd[b].to_numpy()
    o = float(u @ v)
    z = v.copy()
    c_ = 0
    for _ in range(5000):
        for ix in gr:
            z[ix] = v[rng.permutation(ix)]
        c_ += float(u @ z) >= o
    print(f"{a}-{b}: r {np.corrcoef(u, v)[0, 1]:.2f} p {(c_ + 1) / 5001:.4f}; both {int(((Dm[a] > 0) & (Dm[b] > 0)).sum())}, only A {int(((Dm[a] > 0) & (Dm[b] == 0)).sum())}, only B {int(((Dm[a] == 0) & (Dm[b] > 0)).sum())}")
print("\nlog-ratio SD where both have >= 5 reads (tight ratio = one source)")
for a, b in [("Acinetobacter", "Pseudomonas"), ("Acinetobacter", "Stenotrophomonas"), ("Pseudomonas", "Stenotrophomonas"), ("Vibrio", "Shewanella"), ("Cutibacterium", "Staphylococcus"), ("Vibrio", "Pseudomonas")]:
    ra, rb = reads(a)[fn.index], reads(b)[fn.index]
    k = (ra >= 5) & (rb >= 5)
    lv = np.log(ra[k] / rb[k])
    print(f"{a}/{b}: n {int(k.sum())}, SD {lv.std():.2f}, median ratio {np.exp(lv.median()):.2f}")
print("\nby flowcell x country, Acinetobacter/Pseudomonas, n >= 5")
t = fn.assign(a=Dm["Acinetobacter"], p=Dm["Pseudomonas"], st=Dm["Stenotrophomonas"]).groupby(["flowcell", "country_name"]).agg(n=("a", "size"), aci=("a", "sum"), pse=("p", "sum"), ste=("st", "sum"))
print(t[t.n >= 5].astype(int).to_string())
print("\nfinished")
