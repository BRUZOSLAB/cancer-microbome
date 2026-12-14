#!/usr/bin/env python
# ------------------------------------------------------------------------------
# 05_readlevel_summary.py
# Purpose: identity, coverage, evenness and pile-up from readlevel/ (04b).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/05_readlevel_summary.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/05_readlevel_summary.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""05_readlevel_summary.py - identity, coverage, evenness and pile-up from readlevel/ (04b).

Same code for every set: T5 targets (Renibacterium, Leclercia), the positive control
(Endozoicomonas) and the T4 human-associated genera.

Per (set, sample, genome), from the non-competitive minimap2 alignments:
  mates_aligned      mates with >= 80% of the read aligned (qcov >= 0.8)
  frac_aligned       mates_aligned / all extracted mates
  median_identity    over aligned mates; identity = (aligned columns - NM) / aligned columns
  frac_ge97, frac_ge95
Per (set, sample): claimed genome vs best other-genus neighbour, mate by mate:
  share of mates aligned to both where claimed identity > / = / < neighbour, mean gap;
  share of mates whose best genome in the panel is in the claimed genus.
Coverage on the claimed genome (and on the panel genome with most aligned mates):
  breadth (positions with depth > 0), Gini of per-base depth over the whole genome; both
  compared with the same alignments placed uniformly at random (expected breadth/Gini;
  10 simulations). rRNA pile-up: share of aligned mates overlapping rRNA features vs the
  uniform expectation; housekeeping loci (dnaA gyrB recA rpoB rpoC dnaK groL tuf atpD):
  the same. Top 1-kb windows (share of mates in the top 1% of windows vs uniform), with
  the products of the genes there.
Outputs: tables/readlevel_genomes.tsv, tables/readlevel_summary.tsv, tables/readlevel_topwindows.tsv
"""
import sys
sys.dont_write_bytecode = True
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stats_np as S  # noqa: E402

C = HERE.parent
RL = C / "readlevel"
refs = pd.read_csv(C / "refs/references.tsv", sep="\t")
tasks = pd.read_csv(C / "work/tasks.tsv", sep="\t")
HK = {"dnaA", "gyrB", "recA", "rpoB", "rpoC", "dnaK", "groL", "tuf", "atpD"}
rng = np.random.default_rng(7)
NSIM = 10


def genus_of(org):
    w = org.replace("[", "").replace("]", "").split()
    return w[1] if w[0] == "Candidatus" else w[0]


def contigs(acc):
    L, name = {}, None
    for line in open(C / f"refs/genomes/{acc}/genome.fna"):
        if line.startswith(">"):
            name = line[1:].split()[0]
            L[name] = 0
        else:
            L[name] += len(line.strip())
    return L


def gff(acc):
    rows = []
    p = C / f"refs/genomes/{acc}/genome.gff"
    for line in open(p):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("rRNA", "CDS"):
            continue
        gene = re.search(r"(?:^|;)gene=([^;]+)", f[8])
        prod = re.search(r"(?:^|;)product=([^;]+)", f[8])
        rows.append((f[0], f[2], int(f[3]), int(f[4]), gene.group(1) if gene else "",
                     prod.group(1) if prod else ""))
    return pd.DataFrame(rows, columns=["contig", "type", "start", "end", "gene", "product"])


_cache = {}


def genome_info(acc):
    if acc not in _cache:
        L = contigs(acc)
        off, o = {}, 0
        for k, v in L.items():
            off[k] = o
            o += v
        _cache[acc] = (L, off, o, gff(acc))
    return _cache[acc]


def read_aln(path):
    a = pd.read_csv(path, sep="\t", header=None,
                    names=["read", "mate", "contig", "pos", "rspan", "alc", "qlen", "qaln", "nm", "mapq"])
    a = a[a.alc > 0]
    a["identity"] = (a.alc - a.nm) / a.alc
    a["qcov"] = a.qaln / a.qlen
    a["key"] = a.read + "/" + a.mate.astype(str)
    return a[a.qcov >= 0.8]


def interval_mask(G, off, feats):
    m = np.zeros(G + 1, bool)
    for c, s_, e in zip(feats.contig, feats.start, feats.end):
        if c in off:
            m[off[c] + s_ - 1: off[c] + e] = True
    return m


def coverage(a, acc):
    L, off, G, ann = genome_info(acc)
    st = np.array([off.get(c, 0) for c in a.contig]) + a.pos.to_numpy() - 1
    sp = a.rspan.to_numpy()
    diff = np.zeros(G + 1, np.int64)
    np.add.at(diff, st, 1)
    np.add.at(diff, np.minimum(st + sp, G), -1)
    depth = np.cumsum(diff)[:G]
    breadth = float((depth > 0).mean())
    gini = S.gini(depth)
    rr = interval_mask(G, off, ann[ann.type == "rRNA"])
    hk = interval_mask(G, off, ann[(ann.type == "CDS") & ann.gene.isin(HK)])
    csum_rr = np.concatenate([[0], np.cumsum(rr)])
    csum_hk = np.concatenate([[0], np.cumsum(hk)])

    def overl(cs, s_, e_):
        return (cs[np.minimum(e_, G)] - cs[s_]) > 0
    obs_rr = float(overl(csum_rr, st, st + sp).mean()) if len(st) else np.nan
    obs_hk = float(overl(csum_hk, st, st + sp).mean()) if len(st) else np.nan
    W = 1000
    nw = G // W + 1
    win = np.bincount(np.minimum((st + sp // 2) // W, nw - 1), minlength=nw)
    k = max(1, nw // 100)
    top_share = float(np.sort(win)[::-1][:k].sum() / max(len(st), 1))
    eb, eg, err, ehk, ets = [], [], [], [], []
    for _ in range(NSIM):
        s2 = rng.integers(0, np.maximum(G - sp, 1))
        d2 = np.zeros(G + 1, np.int64)
        np.add.at(d2, s2, 1)
        np.add.at(d2, np.minimum(s2 + sp, G), -1)
        dep2 = np.cumsum(d2)[:G]
        eb.append((dep2 > 0).mean())
        eg.append(S.gini(dep2))
        err.append(overl(csum_rr, s2, s2 + sp).mean())
        ehk.append(overl(csum_hk, s2, s2 + sp).mean())
        w2 = np.bincount(np.minimum((s2 + sp // 2) // W, nw - 1), minlength=nw)
        ets.append(np.sort(w2)[::-1][:k].sum() / max(len(s2), 1))
    # top windows annotated
    top = []
    order = np.argsort(win)[::-1][:5]
    rev = sorted(off.items(), key=lambda x: x[1])
    for w in order:
        gpos = w * W
        cname = [c for c, o in rev if o <= gpos][-1]
        lpos = gpos - off[cname] + 1
        g_ = ann[(ann.contig == cname) & (ann.end >= lpos) & (ann.start <= lpos + W)]
        top.append((int(w), cname, int(lpos), int(win[w]), "; ".join(
            f"{t}:{(gn + ' ') if gn else ''}{pr}" for t, gn, pr in zip(g_.type, g_.gene, g_["product"]))[:300]))
    return dict(genome_len=G, breadth=breadth, breadth_expected=float(np.mean(eb)),
                breadth_ratio=breadth / float(np.mean(eb)) if np.mean(eb) > 0 else np.nan,
                gini=gini, gini_expected=float(np.mean(eg)),
                rrna_share=obs_rr, rrna_share_expected=float(np.mean(err)),
                rrna_enrichment=obs_rr / float(np.mean(err)) if np.mean(err) > 0 else np.nan,
                hk_share=obs_hk, hk_share_expected=float(np.mean(ehk)),
                hk_enrichment=obs_hk / float(np.mean(ehk)) if np.mean(ehk) > 0 else np.nan,
                top1pct_window_share=top_share, top1pct_window_share_expected=float(np.mean(ets))), top


gen_rows, sum_rows, top_rows = [], [], []
for t in tasks.itertuples(index=False):
    O = RL / t.set / t.sample
    if not (O / "done").exists():
        print("missing", t.set, t.sample)
        continue
    cnt = pd.read_csv(O / "counts.tsv", sep="\t").iloc[0]
    n_mates = 2 * int(cnt.mate1_found)
    R = refs[refs.set == t.set].drop_duplicates("accession")
    claimed = R[R.role == "claimed"].iloc[0]
    cgenus = genus_of(claimed.organism)
    alns = {}
    for r in R.itertuples(index=False):
        p = O / f"{r.accession}.aln.tsv.gz"
        a = read_aln(p) if p.stat().st_size > 30 else pd.DataFrame(
            columns=["read", "mate", "contig", "pos", "rspan", "alc", "qlen", "qaln", "nm", "mapq", "identity",
                     "qcov", "key"])
        alns[r.accession] = a
        gen_rows.append(dict(set=t.set, sample=t.sample, accession=r.accession, organism=r.organism, role=r.role,
                             genus=genus_of(r.organism), n_mates=n_mates, mates_aligned=len(a),
                             frac_aligned=len(a) / n_mates if n_mates else np.nan,
                             median_identity=float(a.identity.median()) if len(a) else np.nan,
                             mean_identity=float(a.identity.mean()) if len(a) else np.nan,
                             frac_ge97=float((a.identity >= 0.97).mean()) if len(a) else np.nan,
                             frac_ge95=float((a.identity >= 0.95).mean()) if len(a) else np.nan))
    gr = pd.DataFrame([x for x in gen_rows if x["set"] == t.set and x["sample"] == t.sample])
    # identity matrix per mate (best per genus)
    ident = pd.concat({acc: a.set_index("key").identity for acc, a in alns.items() if len(a)}, axis=1) \
        if any(len(a) for a in alns.values()) else pd.DataFrame()
    row = dict(set=t.set, sample=t.sample, taxid=t.taxid, why=t.why, report_clade_pairs=int(cnt.report_clade_pairs),
               pairs_taken=int(cnt.pairs_taken), n_mates=n_mates, claimed=claimed.organism)
    c = gr[gr.accession == claimed.accession].iloc[0]
    row.update(claimed_frac_aligned=c.frac_aligned, claimed_median_identity=c.median_identity,
               claimed_frac_ge97=c.frac_ge97)
    same = gr[gr.genus == cgenus]
    best_same = same.sort_values(["mates_aligned", "median_identity"], ascending=False).iloc[0]
    row.update(best_in_genus=best_same.organism, best_in_genus_frac_aligned=best_same.frac_aligned,
               best_in_genus_median_identity=best_same.median_identity, best_in_genus_frac_ge97=best_same.frac_ge97)
    other = gr[gr.genus != cgenus]
    if len(other) and len(ident):
        nb = other.sort_values(["mates_aligned", "median_identity"], ascending=False).iloc[0]
        row.update(best_neighbour=nb.organism, neighbour_frac_aligned=nb.frac_aligned,
                   neighbour_median_identity=nb.median_identity, neighbour_frac_ge97=nb.frac_ge97)
        gcols = [a for a in same.accession if a in ident.columns]
        ocols = [a for a in other.accession if a in ident.columns]
        bg = ident[gcols].max(axis=1) if gcols else pd.Series(dtype=float)
        bo = ident[ocols].max(axis=1) if ocols else pd.Series(np.nan, index=ident.index)
        both = bg.notna() & bo.notna()
        row.update(mates_aligned_both=int(both.sum()),
                   share_genus_better=float((bg[both] > bo[both]).mean()) if both.any() else np.nan,
                   share_tie=float((bg[both] == bo[both]).mean()) if both.any() else np.nan,
                   share_neighbour_better=float((bg[both] < bo[both]).mean()) if both.any() else np.nan,
                   mean_identity_gap=float((bg[both] - bo[both]).mean()) if both.any() else np.nan,
                   share_mates_genus_only=float((bg.notna() & bo.isna()).sum() / n_mates) if n_mates else np.nan,
                   share_mates_neighbour_only=float((bg.isna() & bo.notna()).sum() / n_mates) if n_mates else np.nan)
    # coverage on claimed genome and on the best genome of the set
    for lab, acc in (("claimed", claimed.accession), ("best", best_same.accession)):
        a = alns[acc]
        if lab == "best" and acc == claimed.accession:
            continue
        if len(a) >= 20:
            cv, top = coverage(a, acc)
            row.update({f"{lab}_{k}": v for k, v in cv.items()})
            if lab == "claimed" or acc != claimed.accession:
                for w, cn, lp, n, ann in top:
                    top_rows.append(dict(set=t.set, sample=t.sample, genome=acc, which=lab, contig=cn, start=lp,
                                         mates=n, share=n / len(a), features=ann))
    sum_rows.append(row)
    print(t.set, t.sample, "done")

pd.DataFrame(gen_rows).to_csv(C / "tables/readlevel_genomes.tsv", sep="\t", index=False)
pd.DataFrame(sum_rows).to_csv(C / "tables/readlevel_summary.tsv", sep="\t", index=False)
pd.DataFrame(top_rows).to_csv(C / "tables/readlevel_topwindows.tsv", sep="\t", index=False)
