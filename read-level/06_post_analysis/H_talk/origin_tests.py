#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# origin_tests.py
# Purpose: does each healthy-foot genus follow the lab run or the place?
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python origin_tests.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/origin_tests.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""origin_tests.py - does each healthy-foot genus follow the lab run or the place?

There were no blanks, but runs and places cross in healthy foot: 27 flowcells and 36 site-years in 120 cells; 411
of 438 samples sit on flowcells shared by several site-years, and 410 in site-years spread over several flowcells.

Rules fixed before any result was seen:
  run test    within one site-year, does detection differ between flowcells? (flowcell labels shuffled within site-year)
  place test  within one flowcell, does detection differ between site-years? (site-year labels shuffled within flowcell)
  Both adjust for log N. Statistic: between-group sum of squares of residuals, B = 10,000, p = (b+1)/(B+1), BH over
  all genera detected in >= 20 foot samples. Primary outcome: atlas detection. Cross-check: log share.
  Call: follows the run / the place at q < 0.05 on detection; a call that log share does not repeat is reported as such.
  Valid only if the controls separate: LAB controls must follow the run, or dilute, more than they follow the place;
  MARINE controls must follow the place and not the run. If they don't, the test is reported as failed.
  Supporting, not a gate: native tumour vs matched host per sequenced pair (a reagent source should not drop in tumour
  libraries); latitude of the place (a smooth gradient is hard to get from batches). Latitudes are approximate, from
  place names, rounded to 0.5 degrees, for rank use only.
Limit: extraction batches were not recorded, so a place effect can't exclude a batch extracted site by site.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
A = HERE.parent
C = A / "C_contam_misassign"
MIN_DET, B, SEED = 20, 10000, 20261031
MARINE = ["Vibrio", "Tenacibaculum", "Shewanella", "Pseudoalteromonas", "Sulfitobacter", "Polaribacter"]
LAB = ["Cutibacterium", "Staphylococcus", "Corynebacterium", "Brevundimonas", "Agrobacterium"]
LAT = {"Nykobing Mors": 57, "Veno Limfjorden": 56.5, "Arcachon": 44.5, "Roscoff": 48.5, "Sylt": 55, "Cork": 52, "Dublin": 53.5,
       "Inc Beach": 52, "Westport": 54, "Wexford": 52.5, "Oualidia": 32.5, "Slikken van Viane": 51.5, "Bodo": 67.5,
       "Hjeltefjorden": 60.5, "Aveiro": 40.5, "Ria Formosa (Algarve)": 37, "Dalnye Zelentsy": 69, "Baiona": 42, "Camarinas": 43,
       "Carril": 42.5, "Combarro": 42.5, "Espasante": 43.5, "Grove": 42.5, "Moana": 42.5, "Muros": 42.5, "Noia": 43,
       "Pais Vasco": 43.5, "Placeres": 42.5, "Rio Anllons": 43, "Loc Gair": 56, "Plymouth": 50.5, "Strollamus": 57.5, "Trag Mor": 57,
       "Wales": 52}


def one_hot(codes):
    return np.eye(codes.max() + 1)[codes]


def resid(Y, X):
    q, _ = np.linalg.qr(X)
    return Y - q @ (q.T @ Y)


def shuffles(labels, strata, rng):
    """B copies of labels, each shuffled within strata."""
    L = np.tile(labels, (B, 1))
    for st in np.unique(strata):
        i = np.flatnonzero(strata == st)
        if len(np.unique(labels[i])) > 1:
            L[:, i] = labels[i][np.argsort(rng.random((B, len(i))), axis=1)]
    return L


def group_sums(r, L, G):
    offs = (L + np.arange(B)[:, None] * G).ravel()
    return np.bincount(offs, weights=np.tile(r, B), minlength=B * G).reshape(B, G)


def perm_test(R, labels, L):
    """p and excess share of residual variance for each column of R."""
    G = labels.max() + 1
    ng = np.bincount(labels, minlength=G).astype(float)
    ng[ng == 0] = 1
    p, eta = np.zeros(R.shape[1]), np.zeros(R.shape[1])
    for j, r in enumerate(R.T):
        obs = ((np.bincount(labels, weights=r, minlength=G)) ** 2 / ng).sum()
        nul = (group_sums(r, L, G) ** 2 / ng).sum(1)
        p[j] = (np.sum(nul >= obs - 1e-12) + 1) / (B + 1)
        eta[j] = (obs - nul.mean()) / (r @ r)
    return p, eta


def bh(p):
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p))
    out[o] = np.minimum(q, 1)
    return out


def ranks(a):
    return np.argsort(np.argsort(a, axis=-1), axis=-1).astype(float)


def latitude_test(r, place, L, lat):
    """rho between place means of r and latitude; labels shuffled within flowcell. Ties in lat broken by rank order."""
    G = place.max() + 1
    ng = np.bincount(place, minlength=G).astype(float)
    obs = np.bincount(place, weights=r, minlength=G) / ng
    nul = group_sums(r, L, G) / ng
    rl = ranks(lat)
    rl = (rl - rl.mean()) / rl.std()
    z = lambda m: (lambda x: (x - x.mean(-1, keepdims=True)) / x.std(-1, keepdims=True))(ranks(m))
    ro, rn = float(z(obs) @ rl / G), z(nul) @ rl / G
    return ro, (np.sum(np.abs(rn) >= abs(ro) - 1e-12) + 1) / (B + 1)


s = pd.read_csv(C / "tables/samples_all.tsv", sep="\t")
foot = s[(s.tissue == "healthy_foot") & (s.N_merged > 0)].reset_index(drop=True)
foot["place"] = foot.location_name + "_" + foot.sampling_year.astype(str)
cat = pd.read_csv(HERE / "contamination_categories.tsv", sep="\t", keep_default_na=False)
cat = cat[cat.n_detected.astype(int) >= MIN_DET].reset_index(drop=True)
ids = cat.taxon_id.astype(int).tolist()

long = pd.read_csv(C / "tables/genus_counts_long.tsv", sep="\t", usecols=["sample_code", "taxon_id", "merged_reads", "detected"])
fl = long[long.sample_code.isin(foot.sample_code) & long.taxon_id.isin(ids)]
det = fl.pivot_table(index="sample_code", columns="taxon_id", values="detected", aggfunc="max").reindex(index=foot.sample_code, columns=ids).fillna(False).astype(float).to_numpy()
rds = fl.pivot_table(index="sample_code", columns="taxon_id", values="merged_reads", aggfunc="sum").reindex(index=foot.sample_code, columns=ids).fillna(0).to_numpy()
assert (det.sum(0).astype(int) == cat.n_detected.astype(int).to_numpy()).all(), "detection does not match the atlas"
N = foot.N_merged.to_numpy(float)
logshare = np.log10((rds + 0.5) / (N[:, None] + 1))
logN = np.log10(N)[:, None]
run = pd.factorize(foot.flowcell)[0]
place = pd.factorize(foot.place)[0]
lat = foot.groupby("place", sort=False).location_name.first().map(LAT).to_numpy(float)
assert np.isfinite(lat).all(), "latitude missing"

rng = np.random.default_rng(SEED)
L_run = shuffles(run, place, rng)     # run test: flowcell labels shuffled within site-year
L_place = shuffles(place, run, rng)   # place test: site-year labels shuffled within flowcell
X_place, X_run = np.c_[one_hot(place), logN], np.c_[one_hot(run), logN]
out = cat[["taxon_id", "taxon_name", "n_detected", "n_blast_approved", "status", "share_kaiju", "rho_ge5", "null_lo", "dilutes", "kit_list", "varies_by_run", "human_strain", "no_blast"]].copy()
for tag, Y in (("det", det), ("log", logshare)):
    out[f"p_run_{tag}"], out[f"eta_run_{tag}"] = perm_test(resid(Y, X_place), run, L_run)
    out[f"p_place_{tag}"], out[f"eta_place_{tag}"] = perm_test(resid(Y, X_run), place, L_place)
    out[f"q_run_{tag}"], out[f"q_place_{tag}"] = bh(out[f"p_run_{tag}"].to_numpy()), bh(out[f"p_place_{tag}"].to_numpy())
R = resid(det, X_run)
lat_res = [latitude_test(R[:, j], place, L_place, lat) for j in range(R.shape[1])]
out["rho_lat"], out["p_lat"] = zip(*lat_res)
out["q_lat"] = bh(out.p_lat.to_numpy())

pairs = pd.read_csv(A.parent / "results/10_pairs/pairs.tsv", sep="\t")
pn = pairs[(pairs.tumour_prep == "native") & (pairs.host_prep == "native")]
raw = s.set_index("sample_code").raw_pairs
pl = long[long.sample_code.isin(set(pn.tumour_code) | set(pn.host_code)) & long.taxon_id.isin(ids)].set_index(["sample_code", "taxon_id"]).merged_reads
up, down = [], []
for t in ids:
    a = np.array([pl.get((c, t), 0) / raw[c] for c in pn.tumour_code])
    b = np.array([pl.get((c, t), 0) / raw[c] for c in pn.host_code])
    up.append(int((a > b).sum()))
    down.append(int((a < b).sum()))
out["tumour_up"], out["tumour_down"], out["native_pairs"] = up, down, len(pn)

out["call_run"] = out.q_run_det < 0.05
out["call_place"] = out.q_place_det < 0.05
out["stable_run"] = out.call_run == (out.q_run_log < 0.05)
out["stable_place"] = out.call_place == (out.q_place_log < 0.05)
out.round(5).to_csv(HERE / "origin_tests.tsv", sep="\t", index=False)

print("genera tested", len(out), "| foot samples", len(foot), "| native pairs", len(pn))
print("run calls", int(out.call_run.sum()), "| place calls", int(out.call_place.sum()), "| both", int((out.call_run & out.call_place).sum()), "| neither", int((~out.call_run & ~out.call_place).sum()))
show = ["taxon_name", "n_detected", "status", "q_run_det", "eta_run_det", "q_place_det", "eta_place_det", "q_run_log", "q_place_log", "rho_ge5", "tumour_up", "tumour_down", "rho_lat", "q_lat"]
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 200, "display.max_colwidth", 26)
print("\nMARINE controls\n", out[out.taxon_name.isin(MARINE)][show].round(3).to_string(index=False))
print("\nLAB controls\n", out[out.taxon_name.isin(LAB)][show].round(3).to_string(index=False))
print("\nTop 25\n", out.sort_values("n_detected", ascending=False).head(25)[show].round(3).to_string(index=False))
print("\nmissing controls:", sorted(set(MARINE + LAB) - set(out.taxon_name)))

# ---- follow-ups to the shared gradient (added after the first results; exploratory, not gates) ----
SEEDS = ["Acinetobacter", "Pseudomonas", "Stenotrophomonas", "Psychrobacter"]
SKIN = ["Cutibacterium", "Staphylococcus", "Corynebacterium"]
FOCUS = SEEDS + ["Leclercia", "Chryseobacterium", "Flavobacterium", "Bradyrhizobium", "Renibacterium-related (not R. salmoninarum)", "Vibrio", "Shewanella", "Endozoicomonas", "Tenacibaculum", "Cutibacterium"]
name = cat.taxon_name.tolist()
ix = {n: i for i, n in enumerate(name)}
pl_names = foot.groupby("place", sort=False).location_name.first().index.to_numpy()
pl_country = foot.groupby("place", sort=False).country_name.first().to_numpy()
pl_year = foot.groupby("place", sort=False).sampling_year.first().to_numpy()

print("\n== A. latitude rho on subsets of site-years (detection adjusted for flowcell and log N) ==")
for label, keep in (("all", np.ones(len(lat), bool)), ("without Spain", pl_country != "Spain"), ("north of 44", lat > 44), ("north of 44, 2017 only", (lat > 44) & (pl_year == 2017))):
    row = []
    for g in FOCUS:
        r = R[:, ix[g]]
        m = np.bincount(place, weights=r, minlength=len(lat)) / np.bincount(place, minlength=len(lat))
        a, b = m[keep], lat[keep]
        ra, rb = ranks(a) - ranks(a).mean(), ranks(b) - ranks(b).mean()
        row.append(f"{g[:8]} {float(ra @ rb / np.sqrt((ra @ ra) * (rb @ rb))):+.2f}")
    print(f"{label} ({keep.sum()} site-years):", " | ".join(row))

print("\n== B. within site-year co-occurrence (r of detection residuals, adjusted for site-year and log N) ==")
Rw = resid(det, X_place)
Rw = Rw / Rw.std(0)
Zb = np.array([np.bincount(place, weights=R[:, j]) / np.bincount(place) for j in range(R.shape[1])]).T
ranksb = (ranks(Zb.T).T - ranks(Zb.T).T.mean(0)) / ranks(Zb.T).T.std(0)
mean_of = lambda M, keys, skip: M[:, [ix[k] for k in keys if k != skip and k in ix]].mean(1)
rows = []
for g in name:
    j = ix[g]
    rows.append({"genus": g, "r_seed": np.corrcoef(Rw[:, j], mean_of(Rw, SEEDS, g))[0, 1], "r_marine": np.corrcoef(Rw[:, j], mean_of(Rw, MARINE, g))[0, 1],
                 "r_skin": np.corrcoef(Rw[:, j], mean_of(Rw, SKIN, g))[0, 1], "rank_seed_between": np.corrcoef(ranksb[:, j], mean_of(ranksb, SEEDS, g))[0, 1],
                 "rank_marine_between": np.corrcoef(ranksb[:, j], mean_of(ranksb, MARINE, g))[0, 1]})
mod = pd.DataFrame(rows).sort_values("r_seed", ascending=False)
print(mod.round(2).head(16).to_string(index=False))
mod.round(4).to_csv(HERE / "origin_module.tsv", sep="\t", index=False)

print("\n== C. same place, two years: detected % (n) ==")
for loc in ("Nykobing Mors", "Hjeltefjorden"):
    for g in FOCUS:
        p = [f"{y}: {100 * det[(foot.location_name == loc) & (foot.sampling_year == y), ix[g]].mean():.0f}%" for y in (2017, 2019)]
        print(f"{loc:15s} {g[:18]:18s}", *p)
print("n:", foot[foot.location_name.isin(["Nykobing Mors", "Hjeltefjorden"])].groupby(["location_name", "sampling_year"]).size().to_dict())

print("\n== D. within one country and year and flowcell: does the site still matter? (site labels shuffled inside country-year-flowcell) ==")
cy = (foot.country_name + "_" + foot.sampling_year.astype(str) + "_" + foot.flowcell).to_numpy()
cy_c = pd.factorize(cy)[0]
L_fine = shuffles(place, cy_c, rng)
Xf = np.c_[one_hot(cy_c), logN]
pf, ef = perm_test(resid(det, Xf), place, L_fine)
print("samples in strata with >=2 sites:", int(sum((foot.groupby(cy_c).place.nunique().reindex(cy_c).to_numpy()) > 1)))
fine = pd.DataFrame({"genus": name, "p_fine": pf, "eta_fine": ef, "q_fine": bh(pf)}).sort_values("p_fine")
print(fine.round(4).head(20).to_string(index=False))
fine.round(5).to_csv(HERE / "origin_fine_site.tsv", sep="\t", index=False)

print("\n== E. rate per million raw pairs and detection by sample type, native libraries ==")
tissues = ["healthy_foot", "host_foot", "host_adductor", "host_mantle", "healthy_mantle", "tumour_haemolymph"]
nat = s[(s.dna_prep == "native") & s.tissue.isin(tissues)]
print(nat.groupby(["tissue", "country_name"]).size().unstack(fill_value=0).to_string())
ml = long[long.sample_code.isin(nat.sample_code) & long.taxon_id.isin(ids)].set_index(["sample_code", "taxon_id"])
for g in FOCUS:
    t = ids[ix[g]]
    line = []
    for ti in tissues:
        codes = nat[nat.tissue == ti].sample_code
        rate = np.array([ml.merged_reads.get((c, t), 0) / raw[c] * 1e6 for c in codes])
        d = np.array([bool(ml.detected.get((c, t), False)) for c in codes])
        line.append(f"{ti.replace('tumour_haemolymph', 'tum').replace('healthy_', 'h_').replace('host_', 'H_')}: {np.median(rate):.2f}/{d.sum()}of{len(d)}")
    print(f"{g[:18]:18s}", "  ".join(line))
