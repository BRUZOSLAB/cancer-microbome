#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 04_kaiju_calibration.py
# Purpose: T9: Kaiju-only taxa of the cohort against Kaiju's pure-cockle floor.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && python scripts/04_kaiju_calibration.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/04_kaiju_calibration.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""04_kaiju_calibration.py — T9: Kaiju-only taxa of the cohort against Kaiju's pure-cockle floor.

Floor rates (per read pair) per taxon (phylum: clade counts over the full lineage) from verification_v3/noise_kaiju:
  escaped (2.2 M real escaped cockle pairs; the realistic floor), frags, sim.
  Unseen taxa get the rule-of-three 95% upper bound 3 / 2.2 M.
Host burden H per sample: worst case = refined pairs (every surviving read host);
  alternative = pairs host_v2 removed (tables/sample_denominators.tsv).

Units:
  Kaiju-only genus and species units (verification_v3/units/kaiju_only_units.tsv:
  Kaiju's own rule passes, Kraken2 does not detect the taxon in that sample)
  expected host reads = escaped rate x H ; ratio = observed Kaiju reads / expected
  per unit: at_or_below_floor (ratio <= 1), within_10x (1 < ratio <= 10), above_10x
Per taxon: median ratio over its units, share of units <= 1 and <= 10, and
  calibration_flag:
     kaiju_floor            median ratio <= 1 (observed at or below the pure-cockle floor)
     kaiju_floor_10x        1 < median ratio <= 10
     kaiju_above_floor      median ratio > 10, taxon seen in the escaped control
     kaiju_unseen_in_control  never called on any pure-cockle set; ratio is against the
                            rule-of-three bound, so it is a LOWER bound on signal/noise
  already_atlas_kaiju_noise: the atlas (v5) already drops this genus' Kaiju reads.
Phyla: results/07_kaiju/<S>.kaiju.phylum.tsv per sample vs the escaped phylum rate;
  Kraken2 phylum reads from results/05_kraken2 show which phyla are Kaiju-only.

Outputs: tables/kaiju_only_taxa_calibration.tsv  (genus + species)
         tables/kaiju_only_units_calibration.tsv (one row per unit)
         tables/kaiju_phylum_calibration.tsv
         tables/sample_signal_to_noise.tsv       (whole-sample Kraken2 and Kaiju S/N)
"""
import glob
import gzip
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

R = C.ROOT
T = f"{C.B}/tables"
TX = C.taxonomy()
KJ = C.kaiju_key_fn(TX)
PAIRS = {"escaped": 2_200_000, "frags": 2_000_000, "sim": 1_999_983}
noise_tab = pd.read_csv(f"{C.V3}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
NOISY = set(noise_tab[noise_tab.kaiju_host_noise_call == "compatible_with_host_noise"].taxid)
PATES = ["1783273", "1752724"]   # Patescibacteria group (CPR); phylum Patescibacteriota (2025)


def phylum_of(t):
    return TX.at_rank(t, "phylum")


def in_cpr(t):
    lin = TX.lineage(t)
    return any(p in lin for p in PATES)


# ---- floor rates per taxon (genus, species, phylum)
rates = {s: {"genus": Counter(), "species": Counter(), "phylum": Counter()} for s in PAIRS}
micro = Counter()
for s in PAIRS:
    with gzip.open(f"{C.V3}/noise_kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            t = line.rstrip("\n").split("\t")[1]
            g, m, _ = KJ(t)
            lin = TX.lineage(t)
            if m:
                micro[s] += 1
                if g:
                    rates[s]["genus"][g] += 1
                    sp = TX.at_rank(t, "species")
                    if sp:
                        rates[s]["species"][sp] += 1
            for a in lin:            # clade counts: phylum ids differ between the 2023 Kaiju
                rates[s]["phylum"][a] += 1   # nodes.dmp and the 2026 taxdump (e.g. CPR phyla)

den = pd.read_csv(f"{T}/sample_denominators.tsv", sep="\t").set_index("sample_code")

# ---- whole-sample signal / noise (Kraken2 bacteria at 0.05; Kaiju genus-resolved microbial)
k_floor = 189 / PAIRS["escaped"]          # recomputed in floor_table.tsv; checked below
ft = pd.read_csv(f"{T}/floor_table.tsv", sep="\t")
row = ft[(ft.input == "escaped") & (ft.classifier.str.startswith("Kraken2")) & (ft.confidence.astype(str) == "0.05")].iloc[0]
assert int(row.bacteria) == 189, row
kj_row = ft[(ft.input == "escaped") & (ft.classifier.str.startswith("Kaiju"))].iloc[0]
kj_gfloor = kj_row.genus_resolved / PAIRS["escaped"]
sn = []
for s, r in den.iterrows():
    bact = 0
    with open(f"{R}/results/05_kraken2/{s}.kraken2.report") as fh:
        for line in fh:
            f = line.split("\t")
            if f[4] == "2":
                bact = int(f[1])
                break
    H = r.pairs_after_host_v2
    sn.append(dict(sample_code=s, disease_status=r.disease_status, tissue_name=r.tissue_name,
                   refined_pairs=H, kraken_bacteria_c005=bact,
                   kraken_sn_worstcase=(bact / H) / k_floor,
                   kaiju_genus_reads=r.N_kaiju, kaiju_sn_worstcase=(r.N_kaiju / H) / kj_gfloor))
sn = pd.DataFrame(sn)
sn.to_csv(f"{T}/sample_signal_to_noise.tsv", sep="\t", index=False, float_format="%.4g")
print("Kraken2 S/N worst case: median %.1f; >1x %.0f%%; >5x %.0f%%" % (
    sn.kraken_sn_worstcase.median(), 100 * (sn.kraken_sn_worstcase > 1).mean(), 100 * (sn.kraken_sn_worstcase > 5).mean()))
print("Kaiju  S/N worst case: median %.2f; >1x %.0f%%; >5x %.0f%%" % (
    sn.kaiju_sn_worstcase.median(), 100 * (sn.kaiju_sn_worstcase > 1).mean(), 100 * (sn.kaiju_sn_worstcase > 5).mean()))

# ---- Kaiju-only units
ko = pd.read_csv(f"{C.V3}/units/kaiju_only_units.tsv", sep="\t", dtype={"taxid": str})
atlas_md = set(pd.read_csv(f"{R}/atlas/tables/samples.tsv", sep="\t").sample_code)
det = pd.read_csv(f"{R}/atlas/tables/detections_genus_long.tsv", sep="\t", dtype={"taxon_id": str})
atlas_kaiju_only = det[det.detected_by == "kaiju"]
units = []
for r in ko.itertuples():
    t = r.taxid if r.taxid == C.ARCO else (TX.resolve(r.taxid) or r.taxid)
    n_esc = rates["escaped"][r.rank][t]
    seen_any = sum(rates[s][r.rank][t] for s in PAIRS) > 0
    rate = (n_esc if n_esc else 3) / PAIRS["escaped"]
    H = den.loc[r.sample, "pairs_after_host_v2"]
    H2 = den.loc[r.sample, "host_v2_removed"]
    ratio = r.reads / (rate * H)
    # worst set: frags/sim rates can exceed the escaped rate (e.g. Campylobacter)
    rate_max = max(rate, rates["frags"][r.rank][t] / PAIRS["frags"], rates["sim"][r.rank][t] / PAIRS["sim"])
    g = t if r.rank == "genus" else (C.ARCO if C.ARCO in TX.lineage(t) else TX.at_rank(t, "genus"))
    units.append(dict(sample=r.sample, rank=r.rank, taxid=t, name=r.name, reads=r.reads, rel_abundance=r.rel_abundance,
                      in_atlas_samples=r.sample in atlas_md, refined_pairs=H, escaped_pairs_called=n_esc,
                      frags_called=rates["frags"][r.rank][t], sim_called=rates["sim"][r.rank][t],
                      seen_in_control=seen_any, expected_host_reads_worstcase=rate * H,
                      obs_over_floor_worstcase=ratio, obs_over_floor_v12escape=r.reads / (rate * H2),
                      obs_over_floor_maxset=r.reads / (rate_max * H),
                      genus_is_atlas_kaiju_noise=(g in NOISY) if g else False, cpr=in_cpr(t)))
u = pd.DataFrame(units)
u["unit_call"] = np.select([~u.seen_in_control, u.obs_over_floor_worstcase <= 1, u.obs_over_floor_worstcase <= 10],
                           ["unseen_in_control", "at_or_below_floor", "within_10x"], "above_10x")
u.to_csv(f"{T}/kaiju_only_units_calibration.tsv", sep="\t", index=False, float_format="%.4g")

rows = []
for (rank, t), g in u.groupby(["rank", "taxid"]):
    med = g.obs_over_floor_worstcase.median()
    seen = bool(g.seen_in_control.iloc[0])
    flag = ("kaiju_unseen_in_control" if not seen else "kaiju_floor" if med <= 1
            else "kaiju_floor_10x" if med <= 10 else "kaiju_above_floor")
    at_n = int(((atlas_kaiju_only.taxon_id.astype(str) == t)).sum()) if rank == "genus" else None
    rows.append(dict(rank=rank, taxid=t, name=g.name.iloc[0], phylum=TX.name.get(phylum_of(t) or "", ""),
                     cpr_patescibacteria=bool(g.cpr.iloc[0]), n_units=len(g), n_units_atlas_samples=int(g.in_atlas_samples.sum()),
                     n_atlas_kaiju_only_detections=at_n,
                     escaped_rate_per_million=g.escaped_pairs_called.iloc[0] / PAIRS["escaped"] * 1e6,
                     frags_called=int(g.frags_called.iloc[0]), sim_called=int(g.sim_called.iloc[0]),
                     median_reads=g.reads.median(), median_obs_over_floor=med,
                     share_units_at_or_below_floor=(g.obs_over_floor_worstcase <= 1).mean(),
                     share_units_within_10x=(g.obs_over_floor_worstcase <= 10).mean(),
                     median_obs_over_floor_v12escape=g.obs_over_floor_v12escape.median(),
                     median_obs_over_floor_maxset=g.obs_over_floor_maxset.median(),
                     flag_if_maxset_floor=("kaiju_floor" if g.obs_over_floor_maxset.median() <= 1 else
                                           "kaiju_floor_10x" if g.obs_over_floor_maxset.median() <= 10 else ""),
                     already_atlas_kaiju_noise=bool(g.genus_is_atlas_kaiju_noise.iloc[0]), calibration_flag=flag))
tx = pd.DataFrame(rows).sort_values(["rank", "median_obs_over_floor"])
tx.to_csv(f"{T}/kaiju_only_taxa_calibration.tsv", sep="\t", index=False, float_format="%.4g")
print(tx.groupby(["rank", "calibration_flag", "already_atlas_kaiju_noise"]).size().to_string())

# ---- phyla
kr_phyla = Counter()
for f in glob.glob(f"{R}/results/05_kraken2/*.kraken2.report"):
    with open(f) as fh:
        for line in fh:
            x = line.split("\t")
            if x[3] == "P":
                kr_phyla[TX.resolve(x[4]) or x[4]] += int(x[1])
per = defaultdict(list)
for f in sorted(glob.glob(f"{R}/results/07_kaiju/*.kaiju.phylum.tsv")):
    s = os.path.basename(f).split(".kaiju.")[0]
    if s not in den.index:
        continue
    H = den.loc[s, "pairs_after_host_v2"]
    with open(f) as fh:
        next(fh)
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if len(x) < 5 or x[3] in ("", "NA"):
                continue
            try:
                t = TX.resolve(x[3]) or x[3]
                n = int(x[2])
            except ValueError:
                continue
            lin = TX.lineage(t)
            if not lin or C.MICROBIAL.isdisjoint(lin):
                continue
            per[t].append((s, n, H))
prow = []
for t, lst in per.items():
    n_esc = rates["escaped"]["phylum"][t]
    rate = (n_esc if n_esc else 3) / PAIRS["escaped"]
    rat = [n / (rate * H) for s, n, H in lst if n >= 10]
    if not rat:
        continue
    med = float(np.median(rat))
    seen = sum(rates[s]["phylum"][t] for s in PAIRS) > 0
    prow.append(dict(phylum=TX.name.get(t, t), taxid=t, cpr_patescibacteria=in_cpr(t),
                     kraken2_reads_cohort=kr_phyla.get(t, 0), kaiju_only_phylum=kr_phyla.get(t, 0) == 0,
                     n_samples_ge10=len(rat), escaped_rate_per_million=n_esc / PAIRS["escaped"] * 1e6,
                     frags_called=rates["frags"]["phylum"][t], sim_called=rates["sim"]["phylum"][t],
                     median_obs_over_floor=med, share_samples_at_or_below_floor=float(np.mean(np.array(rat) <= 1)),
                     share_samples_gt10x=float(np.mean(np.array(rat) > 10)),
                     calibration_flag=("kaiju_unseen_in_control" if not seen else "kaiju_floor" if med <= 1
                                       else "kaiju_floor_10x" if med <= 10 else "kaiju_above_floor")))
pp = pd.DataFrame(prow).sort_values("median_obs_over_floor")
pp.to_csv(f"{T}/kaiju_phylum_calibration.tsv", sep="\t", index=False, float_format="%.4g")
print(pp.groupby(["kaiju_only_phylum", "calibration_flag"]).size().to_string())
print("CPR phyla:", pp[pp.cpr_patescibacteria][["phylum", "median_obs_over_floor", "calibration_flag"]].to_string())
print("Patescibacteria taxids in taxdump:", PATES)

# ---- calibration of the frags/sim-type Kaiju noise: Campylobacter is called 234x in
# frags and 371x in sim but only 2x in the escaped set. Its cohort Kaiju reads against
# the worst-case expectation bound the share of refined reads that behave like frags/sim.
camp = "194"
obs_c, noisy_reads = {}, {}
for s in den.index:
    n = nn = 0
    with gzip.open(f"{C.V3}/kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            g_ = KJ(line.rstrip("\n").split("\t")[1])[0]
            if g_ == camp:
                n += 1
            if g_ in NOISY:
                nn += 1
    obs_c[s], noisy_reads[s] = n, nn
# whole-sample Kaiju S/N once the atlas's 184 Kaiju host-noise genera are removed on both sides
fl_ex = (sum(rates["escaped"]["genus"].values()) - sum(v for g_, v in rates["escaped"]["genus"].items() if g_ in NOISY)) / PAIRS["escaped"]
sn["kaiju_noise_genus_reads"] = sn.sample_code.map(noisy_reads)
sn["kaiju_sn_worstcase_excl_noise_genera"] = ((sn.kaiju_genus_reads - sn.kaiju_noise_genus_reads) / sn.refined_pairs) / fl_ex
sn.to_csv(f"{T}/sample_signal_to_noise.tsv", sep="\t", index=False, float_format="%.4g")
print("Kaiju genus floor excl. noise genera: %.4g%%" % (100 * fl_ex))
print("Kaiju S/N worst case excl. noise genera: median %.2f; >1x %.0f%%; >5x %.0f%%" % (
    sn.kaiju_sn_worstcase_excl_noise_genera.median(), 100 * (sn.kaiju_sn_worstcase_excl_noise_genera > 1).mean(),
    100 * (sn.kaiju_sn_worstcase_excl_noise_genera > 5).mean()))
oc = pd.Series(obs_c)
Hs = den.pairs_after_host_v2.reindex(oc.index)
with open(f"{T}/kaiju_campylobacter_calibration.tsv", "w") as out:
    out.write("set\tcontrol_calls\trate_per_million\tcohort_kaiju_reads\tworstcase_expected\tf_upper\tsamples_ge10\n")
    for s_ in ("frags", "sim", "escaped"):
        rate = rates[s_]["genus"][camp] / PAIRS[s_]
        exp = (rate * Hs).sum()
        out.write(f"{s_}\t{rates[s_]['genus'][camp]}\t{rate*1e6:.4g}\t{int(oc.sum())}\t{exp:.0f}\t"
                  f"{oc.sum()/exp if exp else float('nan'):.4g}\t{int((oc >= 10).sum())}\n")
print(open(f"{T}/kaiju_campylobacter_calibration.tsv").read())
