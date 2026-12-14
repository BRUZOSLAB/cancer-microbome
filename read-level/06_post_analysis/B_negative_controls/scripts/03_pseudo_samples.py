#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_pseudo_samples.py
# Purpose: pure-cockle negative control through the atlas detection rule (T2,
#          T9).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && python scripts/03_pseudo_samples.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/03_pseudo_samples.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""03_pseudo_samples.py — pure-cockle negative control through the atlas detection rule (T2, T9).

Inputs (all certain host; every microbial call is false by construction):
  frags    2,000,000 error-free 150 bp windows of cockle_V1.2 (single-end)
           Kraken2: kraken_frags/ (this folder; reports byte-identical to the August ones)
  escaped  2,200,000 real read pairs (11 samples x 200k, one per country) that the
           V1.2 screen let through and host_v2 removed (verification_v2/noise)
  sim      1,999,983 pairs simulated from host_v2 with 1% SNPs, 0.2% errors (verification_v2/noise)
  Kaiju per-read calls for all three: verification_v3/noise_kaiju (pipeline flags, nr_euk).

Counting is the atlas's (common.py). Rules evaluated per pseudo-sample:
  kraken2        Kraken2 genus clade reads >= 10 and >= 1% of Kraken2 genus-resolved reads
  kaiju_raw      Kaiju's own rule on Kaiju genus reads (Bacteria/Archaea/Viruses)
  kaiju_atlas    kaiju_raw minus the 184 genera the atlas already treats as Kaiju host noise
  merged         Kraken2 reads + Kaiju calls on Kraken2-unclassified reads (noise genera removed)
  atlas_v5       kraken2 OR kaiju_atlas OR merged (the atlas v5 union)
Designs:
  matched_worstcase  one pseudo-sample per cohort sample (563), host reads H = the
                     sample's refined pairs (every surviving read treated as host)
  matched_v12escape  H = pairs host_v2 removed from that sample (what one assembly let through)
  matched_calibrated H = f x refined pairs; f from four marker genera that the escaped set
                     makes and real samples barely contain (Pseudoxanthomonas, Obesumbacterium,
                     Microbispora, Methanosarcina): f = cohort reads / worst-case expectation,
                     the largest of the four (tables/host_burden_calibration.json)
  fixed_H            1,000 pseudo-samples at each fixed H
  split_H            the pool shuffled once and cut into disjoint pseudo-samples of H reads
                     (no resampling; few pseudo-samples at large H)
Denominators:
  real        the sample's own genus-resolved reads + the injected noise reads
              (could host noise ALONE make a detection in this sample?)
  noise_only  only the false reads (the pure negative control: nothing else present)
Escaped pseudo-samples draw from ONE randomly chosen source sample each (keeps
between-sample heterogeneity); frags and sim draw from the pooled per-read rates.
Resampled designs draw with replacement (multinomial).

Outputs (tables/): pure_cockle_atlas_control.tsv, floor_table.tsv, named_genera.tsv,
                   false_detection_grid.tsv, split_design.tsv
"""
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

R = C.ROOT
T = f"{C.B}/tables"
SEED = 20261016
REPS = int(os.environ.get("REPS", 200))
NFIX = 1000
FIXED_H = [100_000, 300_000, 1_000_000, 3_000_000, 10_000_000, 30_000_000]
SPLIT_H = [100_000, 200_000, 500_000, 1_000_000, 2_000_000]
GRID_H = np.unique(np.round(np.logspace(4, 8, 17)).astype(int))
GRID_N = np.array([0, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 1000000])
NAMED = ["Leclercia", "Renibacterium", "Vibrio", "Endozoicomonas", "Staphylococcus", "Cutibacterium",
         "Corynebacterium", "Streptococcus", "Enterococcus"]
RULES = ["kraken2", "kaiju_raw", "kaiju_atlas", "merged", "atlas_v5"]

TX = C.taxonomy()
KJ = C.kaiju_key_fn(TX)
noise_tab = pd.read_csv(f"{C.V3}/tables/kaiju_genera_vs_host_noise.tsv", sep="\t", dtype={"taxid": str})
NOISY = set(noise_tab[noise_tab.kaiju_host_noise_call == "compatible_with_host_noise"].taxid)
N2 = f"{R}/verification_v2/noise"
SETS = {
    "frags": dict(total=2_000_000, desc="2,000,000 error-free 150 bp cockle_V1.2 windows (single-end)",
                  k2=lambda c: (f"{C.B}/kraken_frags/frags.conf{c}.report",
                                f"{C.B}/kraken_frags/frags.conf{c}.classified.tsv.gz", 0)),
    "escaped": dict(total=2_200_000, desc="2,200,000 real escaped cockle read pairs (11 samples, 11 countries)",
                    k2=lambda c: (f"{N2}/escaped.conf{c}.report", f"{N2}/escaped.conf{c}.classified.k2.gz", 1)),
    "sim": dict(total=1_999_983, desc="1,999,983 simulated host_v2 pairs (1% SNP, 0.2% error)",
                k2=lambda c: (f"{N2}/sim.conf{c}.report", f"{N2}/sim.conf{c}.classified.k2.gz", 1)),
}


def cur(t):
    return C.ARCO if t == C.ARCO else (TX.resolve(t) or t)


def gname(t):
    return "Arcobacteraceae" if t == C.ARCO else TX.name.get(t, t)


def src_of(rid, set_):
    return rid.split(":", 1)[0] if set_ == "escaped" else "all"


# ---------------------------------------------------------------- per-read pools
def load_kaiju(set_):
    calls = {}
    with gzip.open(f"{C.V3}/noise_kaiju/{set_}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            rid, t = line.rstrip("\n").split("\t")
            calls[rid] = t
    return calls


def build_pool(set_, conf, kaiju_calls):
    rep, cls, col = SETS[set_]["k2"](conf)
    parent, rank, name, clade = C.kraken_report_tree(rep)
    key = C.kraken_read_keys(parent, rank)
    kcalls = {}
    with gzip.open(cls, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rid, t = (f[0], f[1]) if col == 0 else (f[1], f[2])
            kcalls[rid] = t
    # check: per-read genus counts reproduce the report-derived atlas counts
    rg = C.kraken_report_genus(rep)
    pg = Counter(key(t)[0] for t in kcalls.values() if key(t)[0])
    assert dict(pg) == rg, f"{set_} {conf}: per-read genus counts differ from report"
    assert len(kcalls) == clade.get("1", 0), f"{set_} {conf}: classified count differs from report"
    cats = Counter()
    floor = Counter()
    for rid in set(kcalls) | set(kaiju_calls):
        kt = kcalls.get(rid)
        gk, dk = key(kt) if kt else (None, None)
        jt = kaiju_calls.get(rid)
        gj, jm, dj = KJ(jt) if jt else (None, False, None)
        gk = cur(gk) if gk else None
        gm = gk if gk else (gj if (kt is None and gj and gj not in NOISY) else None)
        cats[(src_of(rid, set_), gk, gj, gm)] += 1
        floor[("k_classified", kt is not None)] += 1
        floor[("k_dom", dk)] += 1
        floor[("j_classified", jt is not None)] += 1
        floor[("j_dom", dj if jm else ("euk" if dj == "2759" else None))] += 1
    return cats, floor, name


def floor_rows(set_, conf, floor, cats, kraken_rep):
    tot = SETS[set_]["total"]
    rows = []
    gk = Counter(); gj = Counter()
    for (s, a, b, m), n in cats.items():
        if a: gk[a] += n
        if b: gj[b] += n
    _, _, _, clade = C.kraken_report_tree(kraken_rep)
    kb, ka, kv = clade.get("2", 0), clade.get("2157", 0), clade.get("10239", 0)
    rows.append(dict(input=set_, classifier="Kraken2 standard-16", confidence=conf, reads=tot,
                     classified=clade.get("1", 0), homo=clade.get("9605", 0), bacteria=kb, archaea=ka, viruses=kv,
                     microbial=kb + ka + kv, microbial_pct=100 * (kb + ka + kv) / tot,
                     bacteria_pct=100 * kb / tot, genus_resolved=sum(gk.values()),
                     genus_resolved_pct=100 * sum(gk.values()) / tot, n_genera=len(gk),
                     top_genera="; ".join(f"{gname(g)} {n}" for g, n in gk.most_common(8))))
    if conf == "0.05":
        jb, ja, jv = floor[("j_dom", "2")], floor[("j_dom", "2157")], floor[("j_dom", "10239")]
        rows.append(dict(input=set_, classifier="Kaiju nr_euk (pipeline defaults)", confidence="n/a", reads=tot,
                         classified=floor[("j_classified", True)], homo=None, bacteria=jb, archaea=ja, viruses=jv,
                         microbial=jb + ja + jv, microbial_pct=100 * (jb + ja + jv) / tot, bacteria_pct=100 * jb / tot,
                         genus_resolved=sum(gj.values()), genus_resolved_pct=100 * sum(gj.values()) / tot,
                         n_genera=len(gj), top_genera="; ".join(f"{gname(g)} {n}" for g, n in gj.most_common(8))))
    return rows


# ---------------------------------------------------------------- sampler
class Sampler:
    def __init__(self, cats, set_):
        self.genera = sorted({g for (_, a, b, m) in cats for g in (a, b, m) if g})
        gi = {g: i for i, g in enumerate(self.genera)}
        G = len(self.genera)
        self.G = G
        srcs = sorted({s for (s, *_ ) in cats})
        self.srcs = srcs
        self.p, self.idx = {}, {}
        for s in srcs:
            items = [(k, n) for k, n in cats.items() if k[0] == s]
            n_called = sum(n for _, n in items)
            tot = SETS[set_]["total"] / len(srcs) if set_ == "escaped" else SETS[set_]["total"]
            self.p[s] = (n_called / tot, np.array([n for _, n in items], float) / n_called)
            self.idx[s] = tuple(np.array([gi[k[j]] if k[j] else G for k, _ in items]) for j in (1, 2, 3))
        self.noisy = np.array([g in NOISY for g in self.genera] + [False])

    def draw(self, rng, H):
        s = self.srcs[rng.integers(len(self.srcs))]
        pc, pv = self.p[s]
        n = rng.binomial(H, pc)
        cnt = rng.multinomial(n, pv) if n else np.zeros(len(pv), int)
        ik, ij, im = self.idx[s]
        G1 = self.G + 1
        return (np.bincount(ik, cnt, G1)[:-1], np.bincount(ij, cnt, G1)[:-1], np.bincount(im, cnt, G1)[:-1])


def detect(n, N_real):
    """atlas rule on noise counts n with denominator N_real + n.sum()."""
    D = N_real + n.sum()
    if D <= 0:
        return np.zeros(len(n), bool)
    return (n >= C.MIN_READS) & (n >= C.MIN_RA * D)


def rules(nk, nj, nm, Nk, Nj, Nm, noisy):
    dk = detect(nk, Nk)
    dj = detect(nj, Nj)
    dja = dj & ~noisy[:-1]
    dm = detect(nm, Nm)
    return {"kraken2": dk, "kaiju_raw": dj, "kaiju_atlas": dja, "merged": dm, "atlas_v5": dk | dja | dm}


# ---------------------------------------------------------------- main
def main():
    rng = np.random.default_rng(SEED)
    den = pd.read_csv(f"{T}/sample_denominators.tsv", sep="\t")
    # Marker calibration of the escaped-type host burden. Four genera are almost
    # pure host noise in the escaped set (Kraken2 0.05). Their cohort read totals
    # divided by what the worst case predicts give the share f of refined reads
    # that behave like escaped host; the largest f is used (conservative).
    esc_rate = {"Pseudoxanthomonas": 83, "Obesumbacterium": 19, "Microbispora": 17, "Methanosarcina": 13}
    obs = Counter()
    for s_ in den.sample_code:
        with open(f"{R}/results/05_kraken2/{s_}.kraken2.report") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[3] == "G" and f[5].strip() in esc_rate:
                    obs[f[5].strip()] += int(f[1])
    fmark = {g: obs[g] / (esc_rate[g] / 2.2e6 * den.pairs_after_host_v2.sum()) for g in esc_rate}
    F_CAL = max(fmark.values())
    den["calibrated_host"] = np.ceil(F_CAL * den.pairs_after_host_v2).astype(np.int64)
    json.dump(dict(marker_obs=dict(obs), f_by_marker=fmark, f_used=F_CAL),
              open(f"{T}/host_burden_calibration.json", "w"), indent=2)
    print("marker calibration:", fmark, "f used", F_CAL, flush=True)
    TISS = {"foot": "foot", "mantle": "mantle", "haemolymph": "haemolymph", "none": "unassigned"}

    def group(r):
        if r.disease_status == "healthy":
            return TISS.get(r.tissue_name, "healthy_other")
        if r.disease_status == "tumor":
            return "tumour_haemolymph"
        return "host_tissue"
    den["group"] = [group(r) for r in den.itertuples()]
    groups = ["foot", "mantle", "haemolymph", "unassigned", "atlas_all_healthy", "tumour_haemolymph",
              "host_tissue", "all_563"]
    gmask = {g: (den.group == g).values for g in groups[:4] + groups[5:7]}
    gmask["atlas_all_healthy"] = (den.disease_status == "healthy").values
    gmask["all_563"] = np.ones(len(den), bool)
    gsize = {g: int(m.sum()) for g, m in gmask.items()}

    atlas = pd.read_csv(f"{R}/atlas/tables/atlas_genus.tsv", sep="\t")
    atlas_prev, atlas_flags = {}, {}
    for r in atlas.itertuples():
        t = cur(str(r.taxon_id))
        atlas_prev[(r.tissue, t)] = r.prevalence
        if isinstance(r.flags, str) and r.flags:
            atlas_flags[t] = r.flags

    out_rows, floor_all, named_rows, grid_rows, split_rows = [], [], [], [], []
    kaiju_cache = {}
    for set_ in SETS:
        kaiju_cache[set_] = load_kaiju(set_)
        for conf in ("0.05", "0.1"):
            cats, floor, _ = build_pool(set_, conf, kaiju_cache[set_])
            floor_all += floor_rows(set_, conf, floor, cats, SETS[set_]["k2"](conf)[0])
            S = Sampler(cats, set_)
            G, names = S.G, [gname(g) for g in S.genera]
            # raw counts of named genera
            gk, gj = Counter(), Counter()
            per_src_k, per_src_j = defaultdict(Counter), defaultdict(Counter)
            for (s, a, b, m), n in cats.items():
                if a: gk[a] += n; per_src_k[a][s] += n
                if b: gj[b] += n; per_src_j[b][s] += n
            name_to_ids = defaultdict(list)
            for g in S.genera:
                name_to_ids[gname(g)].append(g)
            for nm in NAMED:
                ids = name_to_ids.get(nm, [])
                named_rows.append(dict(input=set_, confidence=conf, genus=nm,
                                       kraken2_reads=sum(gk[i] for i in ids),
                                       kaiju_reads=sum(gj[i] for i in ids) if conf == "0.05" else None,
                                       kaiju_sources=";".join(f"{s}:{n}" for i in ids for s, n in per_src_j[i].most_common())
                                       if conf == "0.05" and set_ == "escaped" else "",
                                       kaiju_atlas_noise_genus=any(i in NOISY for i in ids)))
            this_rules = ["kraken2"] if conf == "0.1" else RULES

            # ---- matched designs
            for design, hcol in (("matched_worstcase", "pairs_after_host_v2"), ("matched_v12escape", "host_v2_removed"),
                                 ("matched_calibrated", "calibrated_host")):
                H = den[hcol].values.astype(np.int64)
                Nk = (den.N_kraken_c005 if conf == "0.05" else den.N_kraken_c01).values
                Nj, Nm = den.N_kaiju.values, den.N_merged.values
                acc = {(dn, r): np.zeros((REPS, len(groups), G), np.int32)
                       for dn in ("real", "noise_only") for r in this_rules}
                anyacc = {(dn, r): np.zeros((REPS, len(groups)), np.int32)
                          for dn in ("real", "noise_only") for r in this_rules}
                gm_mat = np.array([gmask[g] for g in groups])  # groups x samples
                for rep in range(REPS):
                    for i in range(len(den)):
                        nk, nj, nm = S.draw(rng, H[i])
                        if max(nk.max(initial=0), nj.max(initial=0), nm.max(initial=0)) < C.MIN_READS:
                            continue
                        for dn in ("real", "noise_only"):
                            if dn == "real":
                                d = rules(nk, nj, nm, Nk[i], Nj[i], Nm[i], S.noisy)
                            else:
                                d = rules(nk, nj, nm, 0, 0, 0, S.noisy)
                            for r in this_rules:
                                if d[r].any():
                                    gi = gm_mat[:, i]
                                    acc[(dn, r)][rep, gi] += d[r]
                                    anyacc[(dn, r)][rep, gi] += 1
                for (dn, r), a in acc.items():
                    for j, g in enumerate(groups):
                        n_s = gsize[g]
                        if n_s == 0:
                            continue
                        prev = a[:, j, :] / n_s
                        hit = np.where(a[:, j, :].sum(0) > 0)[0]
                        pa = anyacc[(dn, r)][:, j] / n_s
                        out_rows.append(dict(input=set_, rule=r, confidence=conf, design=design, denominator=dn,
                                             group=g, n_pseudo_samples=n_s, replicates=REPS, genus="ANY", taxid="",
                                             mean_prevalence_pct=100 * pa.mean(),
                                             p2_5_pct=100 * np.percentile(pa, 2.5), p97_5_pct=100 * np.percentile(pa, 97.5),
                                             max_pct=100 * pa.max(), share_reps_any=float((pa > 0).mean()),
                                             mean_false_genera_per_sample=float(a[:, j, :].sum(1).mean() / n_s)))
                        for k in hit:
                            pk = prev[:, k]
                            tis = g if g in ("foot", "mantle", "haemolymph", "unassigned") else None
                            out_rows.append(dict(input=set_, rule=r, confidence=conf, design=design, denominator=dn,
                                                 group=g, n_pseudo_samples=n_s, replicates=REPS, genus=names[k],
                                                 taxid=S.genera[k], mean_prevalence_pct=100 * pk.mean(),
                                                 p2_5_pct=100 * np.percentile(pk, 2.5),
                                                 p97_5_pct=100 * np.percentile(pk, 97.5), max_pct=100 * pk.max(),
                                                 share_reps_any=float((pk > 0).mean()),
                                                 atlas_prevalence_pct=(100 * atlas_prev[(tis, S.genera[k])]
                                                                       if tis and (tis, S.genera[k]) in atlas_prev else None),
                                                 atlas_flags=atlas_flags.get(S.genera[k], ""),
                                                 kaiju_atlas_noise_genus=S.genera[k] in NOISY))
                print(f"[{set_} {conf} {design}] done", flush=True)

            # ---- fixed-size design, noise-only denominator
            for H in FIXED_H:
                cnt = {r: np.zeros(G, int) for r in this_rules}
                anyc = Counter()
                for _ in range(NFIX):
                    nk, nj, nm = S.draw(rng, H)
                    d = rules(nk, nj, nm, 0, 0, 0, S.noisy)
                    for r in this_rules:
                        cnt[r] += d[r]
                        anyc[r] += bool(d[r].any())
                for r in this_rules:
                    out_rows.append(dict(input=set_, rule=r, confidence=conf, design=f"fixed_H={H}",
                                         denominator="noise_only", group="fixed", n_pseudo_samples=NFIX, replicates=1,
                                         genus="ANY", taxid="", mean_prevalence_pct=100 * anyc[r] / NFIX))
                    for k in np.where(cnt[r] > 0)[0]:
                        out_rows.append(dict(input=set_, rule=r, confidence=conf, design=f"fixed_H={H}",
                                             denominator="noise_only", group="fixed", n_pseudo_samples=NFIX,
                                             replicates=1, genus=names[k], taxid=S.genera[k],
                                             mean_prevalence_pct=100 * cnt[r][k] / NFIX,
                                             atlas_flags=atlas_flags.get(S.genera[k], ""),
                                             kaiju_atlas_noise_genus=S.genera[k] in NOISY))

            # ---- grid: P(any false detection) over host reads H x real denominator N
            for H in GRID_H:
                draws = [S.draw(rng, H) for _ in range(300)]
                for N in GRID_N:
                    for r in this_rules:
                        if r == "merged":
                            continue
                        k = sum(bool(rules(nk, nj, nm, N, N, N, S.noisy)[r].any()) for nk, nj, nm in draws)
                        grid_rows.append(dict(input=set_, rule=r, confidence=conf, H=int(H), N_real=int(N),
                                              p_any_false_detection=k / 300))

            # ---- split design: disjoint pseudo-samples, no resampling
            arr = []
            for (s, a, b, m), n in cats.items():
                arr += [(s, a, b, m)] * n
            tot = SETS[set_]["total"]
            gi = {g: i for i, g in enumerate(S.genera)}
            code = np.full(tot, -1, np.int64)
            keys = list({k for k in arr})
            kidx = {k: i for i, k in enumerate(keys)}
            if set_ == "escaped":   # keep reads in their source sample blocks first
                srcs = sorted({k[0] for k in keys})
                pos = 0
                for s in srcs:
                    sub = [kidx[k] for k in arr if k[0] == s]
                    block = np.full(200_000, -1, np.int64)
                    block[:len(sub)] = sub
                    code[pos:pos + 200_000] = block
                    pos += 200_000
            else:
                code[:len(arr)] = [kidx[k] for k in arr]
            ik = np.array([gi[k[1]] if k[1] else G for k in keys] + [G])
            ij = np.array([gi[k[2]] if k[2] else G for k in keys] + [G])
            im = np.array([gi[k[3]] if k[3] else G for k in keys] + [G])
            designs = [("split_by_source_sample", 200_000, False)] if set_ == "escaped" else []
            designs += [(f"split_H={h}", h, True) for h in SPLIT_H if h <= tot]
            for dname, h, shuffle in designs:
                c = rng.permutation(code) if shuffle else code
                nchunk = tot // h
                hits = Counter()
                any_ = Counter()
                for q in range(nchunk):
                    ch = c[q * h:(q + 1) * h]
                    ch = np.where(ch < 0, len(keys), ch)
                    nk = np.bincount(ik[ch], minlength=G + 1)[:-1]
                    nj = np.bincount(ij[ch], minlength=G + 1)[:-1]
                    nm = np.bincount(im[ch], minlength=G + 1)[:-1]
                    d = rules(nk, nj, nm, 0, 0, 0, S.noisy)
                    for r in this_rules:
                        any_[r] += bool(d[r].any())
                        for k in np.where(d[r])[0]:
                            hits[(r, names[k])] += 1
                for r in this_rules:
                    split_rows.append(dict(input=set_, confidence=conf, design=dname, rule=r, n_pseudo_samples=nchunk,
                                           n_with_any_false_detection=any_[r],
                                           genera_detected="; ".join(f"{g} {n}/{nchunk}" for (rr, g), n in
                                                                     sorted(hits.items(), key=lambda x: -x[1]) if rr == r)))
            print(f"[{set_} {conf}] fixed/grid/split done", flush=True)

    os.makedirs(T, exist_ok=True)
    pd.DataFrame(out_rows).to_csv(f"{T}/pure_cockle_atlas_control.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(floor_all).to_csv(f"{T}/floor_table.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(named_rows).to_csv(f"{T}/named_genera.tsv", sep="\t", index=False)
    pd.DataFrame(grid_rows).to_csv(f"{T}/false_detection_grid.tsv", sep="\t", index=False)
    pd.DataFrame(split_rows).to_csv(f"{T}/split_design.tsv", sep="\t", index=False)
    json.dump(dict(seed=SEED, reps=REPS, nfix=NFIX, fixed_H=FIXED_H, split_H=SPLIT_H, grid_H=GRID_H.tolist(),
                   grid_N=GRID_N.tolist(), min_reads=C.MIN_READS, min_ra=C.MIN_RA,
                   kaiju_noise_genera_excluded=len(NOISY)),
              open(f"{T}/pseudo_samples.params.json", "w"), indent=2)


if __name__ == "__main__":
    main()
