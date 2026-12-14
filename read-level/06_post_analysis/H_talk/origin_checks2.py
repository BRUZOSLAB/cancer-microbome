#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# origin_checks2.py
# Purpose: true library totals, and the checks that depend on them.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python origin_checks2.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/origin_checks2.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""origin_checks2.py - true library totals, and the checks that depend on them.

raw_pairs in samples_all.tsv is the number of pairs we received. For the 66 BAM-sourced libraries that is only the
unmapped reads (1.6-7% of what was sequenced), so anything per raw pair is inflated about 60-fold for them. Totals here
come from fastq_from_bam/<code>.idxstats: (mapped + unmapped) / 2.
  1 totals by library type (library_totals.tsv)
  2 tumour vs matched host per true million pairs, against the old denominator
  3 paired CLR split by preservative: in the 7 Irish pairs both sides were in 70% ethanol, so RNAlater vs frozen can't
    explain a difference there
  4 detection by country and year
  5 neighbours in sample number: are samples with adjacent numbers within a site-year alike, beyond site-year, flowcell
    and log N? Extraction batches were not recorded; this is the nearest proxy. Numbers may also follow field or tank order
  6 foot dilution with the true load (one healthy foot library is BAM)
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
A = HERE.parent
ROOT = A.parent
C = A / "C_contam_misassign"
B, SEED = 10000, 20261101
ETHANOL = ("ICCE", "IDCE", "ITCE", "IXCE", "IWCE")
FOCUS = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter", "Leclercia", "Chryseobacterium", "Flavobacterium", "Bradyrhizobium",
         "Renibacterium-related (not R. salmoninarum)", "Vibrio", "Shewanella", "Endozoicomonas", "Tenacibaculum", "Arcobacteraceae",
         "Cutibacterium", "Staphylococcus", "Corynebacterium", "Brevundimonas"]
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 30)


def resid(Y, X):
    q, _ = np.linalg.qr(X)
    return Y - q @ (q.T @ Y)


def spearman(a, b):
    ra, rb = pd.Series(a).rank().to_numpy(), pd.Series(b).rank().to_numpy()
    return float(np.corrcoef(ra, rb)[0, 1])


def bh(p):
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t")
m = pd.read_csv(ROOT / "results/09_tables/sample_metadata.tsv", sep="\t", keep_default_na=False)
s = s.merge(m[["sample_code", "source", "microbial_pairs_bracken"]], on="sample_code")
tot = {}
for code in s[s.source == "BAM"].sample_code:
    t = pd.read_csv(ROOT / f"fastq_from_bam/{code}.idxstats", sep="\t", header=None, names=["ref", "length", "mapped", "unmapped"])
    tot[code] = (t.mapped.sum() + t.unmapped.sum()) / 2
s["total_pairs"] = s.sample_code.map(tot).fillna(s.raw_pairs).astype(float)
s["load_true"] = s.N_merged / s.total_pairs * 1e6
s["ethanol"] = s.sample_code.str[:4].isin(ETHANOL)
s[["sample_code", "tissue", "dna_prep", "source", "raw_pairs", "total_pairs", "N_merged", "load_true", "ethanol"]].to_csv(HERE / "library_totals.tsv", sep="\t", index=False)

print("== 1. totals by library type (millions of pairs; load = merged microbial reads per true million) ==")
print(s.groupby(["tissue", "dna_prep", "source"]).agg(n=("raw_pairs", "size"), raw_M=("raw_pairs", lambda x: x.median() / 1e6), true_M=("total_pairs", lambda x: x.median() / 1e6),
                                                       old_load=("load_per_M_raw", "median"), true_load=("load_true", "median")).round(1).to_string())

long = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t", usecols=["sample_code", "taxon_id", "taxon_name", "kraken_reads", "merged_reads", "detected"])
cat = pd.read_csv(HERE / "contamination_categories.tsv", sep="\t", keep_default_na=False)
tid = dict(zip(cat.taxon_name, cat.taxon_id.astype(int)))
pairs = pd.read_csv(ROOT / "results/10_pairs/pairs.tsv", sep="\t")
sx = s.set_index("sample_code")
pairs["ts"], pairs["hs"] = pairs.tumour_code.map(sx.source), pairs.host_code.map(sx.source)
pairs["ethanol"] = pairs.host_code.str[:4].isin(ETHANOL)
nat = pairs[(pairs.tumour_prep == "native") & (pairs.host_prep == "native")]
same = nat[nat.ts == nat.hs]
print(f"\n== 2. tumour vs host: native pairs {len(nat)}, same source {len(same)} ==")
for label, sub in (("native", nat), ("native, same source", same)):
    for col in ("N_kraken", "N_merged", "microbial_pairs_bracken"):
        t, h = sub.tumour_code, sub.host_code
        for den in ("raw_pairs", "total_pairs"):
            lr = np.log((sx[col][t].to_numpy(float) / sx[den][t].to_numpy(float)) / (sx[col][h].to_numpy(float) / sx[den][h].to_numpy(float)))
            print(f"{label:20s} {col:24s} per {den:12s} lower in tumour {int((lr < 0).sum()):2d}/{len(lr)}  median tumour/host {np.exp(np.median(lr)):.2f}")
pl = long[long.sample_code.isin(set(pairs.tumour_code) | set(pairs.host_code))].set_index(["sample_code", "taxon_id"])
rows = []
for g in FOCUS:
    r = {"genus": g[:20]}
    for label, sub in (("nat", nat), ("same", same)):
        for col, tag in (("merged_reads", "m"), ("kraken_reads", "k")):
            a = np.array([pl[col].get((c, tid[g]), 0) / sx.total_pairs[c] for c in sub.tumour_code])
            b = np.array([pl[col].get((c, tid[g]), 0) / sx.total_pairs[c] for c in sub.host_code])
            r[f"{label}_{tag}"] = f"{int((a > b).sum())}up/{int((a < b).sum())}dn"
    a = np.array([pl.merged_reads.get((c, tid[g]), 0) / sx.raw_pairs[c] for c in nat.tumour_code])
    b = np.array([pl.merged_reads.get((c, tid[g]), 0) / sx.raw_pairs[c] for c in nat.host_code])
    r["OLD_nat_m"] = f"{int((a > b).sum())}up/{int((a < b).sum())}dn"
    rows.append(r)
print(pd.DataFrame(rows).to_string(index=False))

print("\n== 3. paired CLR split by preservative (tumour minus host) ==")
clr = pd.read_csv(A / "A_stats_depth/paired_all_tiers/clr_matrix_all38_bracken_genus.tsv", sep="\t").set_index("sample_code")
key = {"Acinetobacter": "469", "Stenotrophomonas": "40323", "Psychrobacter": "497"}
for g, k in key.items():
    d = clr[k].reindex(pairs.tumour_code).to_numpy() - clr[k].reindex(pairs.host_code).to_numpy()
    lo = lambda mask: f"{int((d[mask] < 0).sum())}/{int(mask.sum())}"
    e, n_ = pairs.ethanol.to_numpy(), ~pairs.ethanol.to_numpy()
    tn = ((pairs.tumour_prep == "native") & (pairs.host_prep == "native")).to_numpy()
    src = (pairs.ts == pairs.hs).to_numpy()
    print(f"{g:18s} lower: all {lo(np.ones(len(d), bool))} | ethanol {lo(e)} | not ethanol {lo(n_)} | ethanol native {lo(e & tn)} | not ethanol native {lo(n_ & tn)} | same source {lo(src)} | mixed source {lo(~src)}")
print(pairs[pairs.ethanol][["individual", "tier", "tumour_prep", "host_prep", "ts", "hs"]].to_string(index=False))

foot = s[(s.tissue == "healthy_foot") & (s.N_merged > 0)].reset_index(drop=True)
foot["place"] = foot.location_name + "_" + foot.sampling_year.astype(str)
c49 = cat[cat.n_detected.astype(int) >= 20].reset_index(drop=True)
ids = c49.taxon_id.astype(int).tolist()
fl = long[long.sample_code.isin(foot.sample_code) & long.taxon_id.isin(ids)]
det = fl.pivot_table(index="sample_code", columns="taxon_id", values="detected", aggfunc="max").reindex(index=foot.sample_code, columns=ids).fillna(False).astype(float).to_numpy()
ix = {n: i for i, n in enumerate(c49.taxon_name)}

print("\n== 4. detection % by country and year ==")
tab = pd.DataFrame({g[:10]: det[:, ix[g]] * 100 for g in FOCUS})
tab["cy"] = (foot.country_name.str[:9] + "_" + foot.sampling_year.astype(str)).to_numpy()
print(pd.concat([tab.groupby("cy").size().rename("n"), tab.groupby("cy").mean().round(0).astype(int)], axis=1).to_string())

print("\n== 5. neighbours in sample number ==")
foot["num"] = foot.sample_code.map(lambda c: int(re.search(r"_\D*(\d+)", c).group(1)))
run = pd.factorize(foot.flowcell)[0]
place = pd.factorize(foot.place)[0]
one_hot = lambda c: np.eye(c.max() + 1)[c]
X = np.c_[one_hot(place), one_hot(run), np.log10(foot.N_merged.to_numpy(float))]
R = resid(det, np.linalg.svd(X, full_matrices=False)[0][:, np.linalg.svd(X, compute_uv=False) > 1e-8])
R = R / np.where(R.std(0) > 0, R.std(0), 1)
order = foot.sort_values(["place", "num"]).index.to_numpy()
adj = [(i, j) for i, j in zip(order[:-1], order[1:]) if place[i] == place[j]]
a, b = np.array(adj).T
print("adjacent pairs", len(a), "| repeated numbers within site-year:", int(foot.duplicated(["place", "num"]).sum()))
rng = np.random.default_rng(SEED)
P = np.tile(np.arange(len(foot)), (B, 1))
for st in np.unique(place):
    i = np.flatnonzero(place == st)
    P[:, i] = i[np.argsort(rng.random((B, len(i))), axis=1)]
obs = (R[a] * R[b]).sum(0) / len(a)
nul = np.stack([(R[P[:, a], j] * R[P[:, b], j]).sum(1) / len(a) for j in range(R.shape[1])], axis=1)
p_adj = ((nul >= obs - 1e-12).sum(0) + 1) / (B + 1)
adjt = pd.DataFrame({"genus": c49.taxon_name.str[:28], "n_detected": c49.n_detected, "status": c49.status, "r_neighbour": obs.round(3), "null_mean": nul.mean(0).round(3), "p": p_adj, "q": bh(p_adj).round(4)}).sort_values("p")
print(adjt.head(16).to_string(index=False))
print(adjt[adjt.genus.isin([g[:28] for g in FOCUS])].to_string(index=False))
adjt.to_csv(HERE / "origin_neighbours.tsv", sep="\t", index=False)
modg = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter", "Leclercia"]
score = resid(det[:, [ix[g] for g in modg]].sum(1), np.c_[one_hot(place), one_hot(run)[:, 1:], np.log10(foot.N_merged.to_numpy(float))])
ob5 = (score[a] * score[b]).sum() / (score @ score / len(score)) / len(a)
nu5 = (score[P[:, a]] * score[P[:, b]]).sum(1) / (score @ score / len(score)) / len(a)
print(f"five-genus score: neighbour r {ob5:.3f}, null mean {nu5.mean():.3f}, p {(np.sum(nu5 >= ob5) + 1) / (B + 1):.4f}")
print("genera per sample (of the five):", pd.Series(det[:, [ix[g] for g in modg]].sum(1).astype(int)).value_counts().sort_index().to_dict())

print("\n== 6. foot dilution with the true load ==")
rf = fl.pivot_table(index="sample_code", columns="taxon_id", values="merged_reads", aggfunc="sum").reindex(index=foot.sample_code, columns=ids).fillna(0).to_numpy()
print("BAM libraries among foot:", int((foot.source == "BAM").sum()))
for g in ("Cutibacterium", "Vibrio", "Staphylococcus", "Stenotrophomonas", "Psychrobacter"):
    k = rf[:, ix[g]] >= 5
    sh = np.log(rf[k, ix[g]] / foot.N_merged[k].to_numpy(float))
    print(f"{g:18s} rho old load {spearman(sh, np.log(foot.load_per_M_raw[k])):.4f} | true load {spearman(sh, np.log(foot.load_true[k])):.4f} | n {int(k.sum())}")

print("\n== 7. collection era on the same flowcell (2017-18 vs 2019-20; era shuffled within flowcell) ==")
early = (foot.sampling_year <= 2018).to_numpy()
fc = foot.groupby("flowcell").sampling_year.apply(lambda y: (y <= 2018).any() and (y >= 2019).any())
shared = foot.flowcell.map(fc).to_numpy(bool)
print("flowcells with both eras:", int(fc.sum()), "of", len(fc), "| samples early/late on them:", int((shared & early).sum()), int((shared & ~early).sum()), "| late samples overall:", int((~early).sum()))
L = np.tile(early, (B, 1))
for st in np.unique(run[shared]):
    i = np.flatnonzero(shared & (run == st))
    L[:, i] = early[i][np.argsort(rng.random((B, len(i))), axis=1)]
rows = []
for g, j in ix.items():
    y = det[:, j]
    gap = y[shared & early].mean() - y[shared & ~early].mean()
    nul = (y[shared] * L[:, shared]).sum(1) / (early & shared).sum() - (y[shared] * ~L[:, shared]).sum(1) / (~early & shared).sum()
    rows.append({"genus": g[:28], "status": c49.status[j], "all_early": f"{int(y[early].sum())}/{int(early.sum())}", "all_late": f"{int(y[~early].sum())}/{int((~early).sum())}",
                 "same_fc_early_%": round(100 * y[shared & early].mean(), 1), "same_fc_late_%": round(100 * y[shared & ~early].mean(), 1), "p": (np.sum(np.abs(nul) >= abs(gap) - 1e-12) + 1) / (B + 1)})
era = pd.DataFrame(rows)
era["q"] = bh(era.p.to_numpy()).round(4)
era["gap"] = era["same_fc_early_%"] - era["same_fc_late_%"]
era.to_csv(HERE / "origin_era.tsv", sep="\t", index=False)
print(era.sort_values("gap", ascending=False).head(14).to_string(index=False))
print(era.sort_values("gap").head(8).to_string(index=False))

print("\n== 8. does the five-genus signal add DNA? healthy foot, reads per true million pairs ==")
kf = fl.pivot_table(index="sample_code", columns="taxon_id", values="kraken_reads", aggfunc="sum").reindex(index=foot.sample_code, columns=ids).fillna(0).to_numpy()
per_m = lambda M: M / foot.total_pairs.to_numpy(float)[:, None] * 1e6
mod_rate = per_m(rf[:, [ix[g] for g in modg]]).sum(1)
skin = ["Cutibacterium", "Staphylococcus", "Corynebacterium"]
sk_rate = per_m(rf[:, [ix[g] for g in skin]]).sum(1)
rest = foot.load_true.to_numpy() - mod_rate - sk_rate
print("median total load", round(float(foot.load_true.median()), 1), "| five-genus share of load, median", round(float(np.median(mod_rate / foot.load_true)), 3))
print("spearman with the REST of the load: five genera", round(spearman(mod_rate, rest), 3), "| skin", round(spearman(sk_rate, rest), 3))
t8 = pd.DataFrame({"cy": (foot.country_name.str[:9] + "_" + foot.sampling_year.astype(str)).to_numpy(), "load": foot.load_true, "five": mod_rate, "skin": sk_rate, "rest": rest})
print(t8.groupby("cy").median().round(1).assign(n=t8.groupby("cy").size()).to_string())
print("five-genus rate quantiles (per M):", np.quantile(mod_rate, [.1, .25, .5, .75, .9, .99]).round(2).tolist(), "| skin:", np.quantile(sk_rate, [.1, .25, .5, .75, .9, .99]).round(2).tolist())

print("\n== 9. the paired result by era ==")
pairs["year"] = pairs.host_code.str.extract(r"CE(\d\d)_")[0].astype(int) + 2000
hd = long[long.taxon_id.isin([469, 40323, 497])].set_index(["sample_code", "taxon_id"]).detected
for g, k in key.items():
    d = clr[k].reindex(pairs.tumour_code).to_numpy() - clr[k].reindex(pairs.host_code).to_numpy()
    host_has = np.array([bool(hd.get((c, int(k)), False)) for c in pairs.host_code])
    txt = [f"{y}: {int((d[(pairs.year == y).to_numpy()] < 0).sum())}/{int((pairs.year == y).sum())}" for y in sorted(pairs.year.unique())]
    print(f"{g:18s} lower by year", " ".join(txt), "| host has it:", f"{int((d[host_has] < 0).sum())}/{int(host_has.sum())}", "| host lacks it:", f"{int((d[~host_has] < 0).sum())}/{int((~host_has).sum())}")

print("\n== 10. does the signal behave like a constant background? spread between animals inside one site-year ==")
log_rate = lambda M: np.log10(np.maximum(M.sum(1), 0) + 0.05)
sets = {"five genera": modg, "skin genera": skin, "Vibrio": ["Vibrio"], "Endozoicomonas": ["Endozoicomonas"]}
for nm, gs in sets.items():
    y = log_rate(per_m(rf[:, [ix[g] for g in gs]]))
    within = pd.Series(y).groupby(foot.place.to_numpy()).agg(lambda v: np.quantile(v, .9) - np.quantile(v, .1) if len(v) >= 9 else np.nan).dropna()
    print(f"{nm:16s} p90/p10 inside a site-year: median {10 ** within.median():.0f}-fold (site-years {len(within)}) | overall {10 ** (np.quantile(y, .9) - np.quantile(y, .1)):.0f}-fold")
sc = pd.Series(det[:, [ix[g] for g in modg]].sum(1).astype(int))
print("Spain 2018 animals by number of the five genera:", sc[(foot.country_name == "Spain").to_numpy() & (foot.sampling_year == 2018).to_numpy()].value_counts().sort_index().to_dict())
print("France 2017:", sc[(foot.country_name == "France").to_numpy()].value_counts().sort_index().to_dict())

print("\n== 11. module membership: co-occurrence with the seed genera within site-year (genus left out of the seed mean; labels shuffled within site-year) ==")
one = np.c_[one_hot(place), np.log10(foot.N_merged.to_numpy(float))]
Rw = resid(det, one)
Rw = Rw / np.where(Rw.std(0) > 0, Rw.std(0), 1)
seeds = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter"]
rows = []
for g, j in ix.items():
    sd = Rw[:, [ix[k] for k in seeds if k != g]].mean(1)
    sd = sd / sd.std()
    ob = float(Rw[:, j] @ sd / len(sd))
    nu = (Rw[P, j] * sd).sum(1) / len(sd)
    rows.append({"genus": g[:28], "r_seed": round(ob, 3), "p": (np.sum(nu >= ob - 1e-12) + 1) / (B + 1)})
mem = pd.DataFrame(rows)
mem["q"] = bh(mem.p.to_numpy()).round(4)
mem = mem.merge(era[["genus", "same_fc_early_%", "same_fc_late_%", "q"]].rename(columns={"q": "q_era"}), on="genus").sort_values("r_seed", ascending=False)
mem.to_csv(HERE / "origin_membership.tsv", sep="\t", index=False)
print(mem.head(16).to_string(index=False))
