#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_score.py
# Purpose: score BLAST hits with the rules of
#          verification_v3/scripts/06_combine.py (genus units).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/K_blastn_task" && python scripts/03_score.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/K_blastn_task/scripts/03_score.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""03_score.py - score BLAST hits with the rules of verification_v3/scripts/06_combine.py (genus units).

Per read: best hits = all hits at the read's maximum bitscore.
  agree          a best hit with pident >= 90 whose lineage contains the genus T
  nohit          no hit at e <= 1e-5
  uninformative  no best hit resolves to genus rank (or T)
  far            best pident < 90 or < 80% of the read aligned
  disagree_close otherwise
Per detection (sample x genus, per query set): informative = agree + far + disagree_close;
  confirmed  informative >= 5 and agree / informative >= 0.5
  no_hit     nohit >= half the reads;  no_close_hit  nohit + uninformative + far >= half;  else disagrees
A detection is BLAST-approved if any of its units (Kraken2 or Kaiju-only) is confirmed, as in the atlas.

USE: 03_score.py megablast [pilot]  -> rescores megablast_hits.tsv.gz; must reproduce every original read category
     03_score.py blastn     -> scores blastn_out/*.tsv.gz (all chunks must be done), writes the comparison
"""
import os
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

R = Path(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
V = R / "verification_v3"
OUT = R / "analysis_20261016/K_blastn_task"
sys.path.insert(0, str(V / "scripts"))
import v3common as vc  # noqa: E402

GENUS_PID, MIN_QCOV, MIN_AGREE, MIN_FRAC = 90.0, 0.8, 5, 0.5
mode = sys.argv[1]
BASE = OUT / sys.argv[2] if len(sys.argv) > 2 else OUT   # e.g. "pilot"
TX = vc.Taxonomy(str(V / "taxonomy" / (V / "taxonomy/CURRENT").read_text().strip()))
q = pd.read_csv(BASE / "queries.tsv", sep="\t")

if mode == "megablast":
    files = [OUT / "megablast_hits.tsv.gz"]
else:
    chunks = (BASE / "chunks.txt").read_text().split()
    notdone = [c for c in chunks if not (BASE / "blastn_out" / f"{c}.done").exists()]
    if notdone:
        sys.exit(f"REFUSING: {len(notdone)} chunks not done: {notdone[:5]}")
    nq = sum(int((BASE / "blastn_out" / f"{c}.done").read_text().split("\n")[1].split("\t")[1]) for c in chunks)
    if nq != len(q):
        sys.exit(f"REFUSING: {nq} queries in done files, {len(q)} in queries.tsv")
    files = [BASE / "blastn_out" / f"{c}.tsv.gz" for c in chunks]

rows = defaultdict(list)
for f in files:
    with gzip.open(f, "rt") as fh:
        for line in fh:
            qid, acc, stax, pid, ln, ql, ev, bits = line.rstrip("\n").split("\t")
            rows[qid].append((float(bits), stax, float(pid), int(ln) / int(ql)))
best = {}
for qid, hs in rows.items():
    top = max(h[0] for h in hs)
    b = [(rt, pid, qc) for bits, stax, pid, qc in hs if bits == top
         for t in stax.split(";") if (rt := TX.resolve(t))]
    tops = [h for h in hs if h[0] == top]
    best[qid] = (max(h[2] for h in tops), max(h[3] for h in tops), b)


def resolved_at(call, T):
    lin = TX.lineage(call)
    return bool(lin) and (T in lin or any(TX.rank.get(a) == "genus" for a in lin))


def category(qid, T):
    if qid not in best:
        return "nohit", None
    bp, bq, hits = best[qid]
    if any(pi >= GENUS_PID and T in TX.lineage(t) for t, pi, _ in hits):
        return "agree", bp
    if not any(resolved_at(t, T) for t, _, _ in hits):
        return "uninformative", bp
    if bp < GENUS_PID or bq < MIN_QCOV:
        return "far", bp
    return "disagree_close", bp


res = [category(r.qid, str(r.taxid)) for r in q.itertuples()]
q[f"cat_{mode}"] = [c for c, _ in res]
q[f"best_pident_{mode}"] = [p for _, p in res]


def unit_status(g, col):
    c = Counter(g[col])
    n = len(g)
    inf = c["agree"] + c["far"] + c["disagree_close"]
    if inf >= MIN_AGREE and c["agree"] / inf >= MIN_FRAC:
        return "confirmed"
    if c["nohit"] >= 0.5 * n:
        return "no_hit"
    if c["nohit"] + c["uninformative"] + c["far"] >= 0.5 * n:
        return "no_close_hit"
    return "disagrees"


names = {1849822: "Paraclostridium", 146: "Spirochaeta", 157: "Treponema", 1485: "Clostridium",
         28228: "Colwellia", 1298: "Deinococcus"}
if mode == "megablast":
    bad = (q.category != q.cat_megablast).sum()
    print(f"read categories reproduced: {len(q) - bad} of {len(q)} (mismatches {bad})")
    u = q.groupby(["set", "sample", "taxid"]).apply(lambda g: unit_status(g, "cat_megablast")).rename("status").reset_index()
    orig = pd.concat([pd.read_csv(V / c / "confirmation_long.tsv", sep="\t", usecols=["sample", "rank", "taxid", "blast_status"])
                      .query("rank == 'genus'").assign(set=s) for s, c in (("blast", "confirmation"), ("blast_kaiju", "confirmation_kaiju"))])
    m = u.merge(orig, on=["set", "sample", "taxid"], how="left")
    print(f"unit statuses reproduced: {(m.status == m.blast_status).sum()} of {len(m)}")
    appr = u.groupby(["sample", "taxid"]).status.apply(lambda s: (s == "confirmed").any()).groupby("taxid").sum()
    print("approved detections per genus:", {names[t]: int(v) for t, v in appr.items()})
    sys.exit(0 if bad == 0 and (m.status == m.blast_status).all() else 1)

# blastn: compare with megablast on the same reads
q = q.rename(columns={"category": "cat_megablast"})
q["genus"] = q.taxid.map(names)
q.to_csv(BASE / "reads_megablast_vs_blastn.tsv", sep="\t", index=False)
u = (q.groupby(["genus", "set", "sample", "taxid"])
     .apply(lambda g: pd.Series({"megablast": unit_status(g, "cat_megablast"), "blastn": unit_status(g, "cat_blastn")}))
     .reset_index())
u.to_csv(BASE / "units_megablast_vs_blastn.tsv", sep="\t", index=False)
det = u.groupby(["genus", "sample"]).agg(megablast=("megablast", lambda s: (s == "confirmed").any()),
                                        blastn=("blastn", lambda s: (s == "confirmed").any())).reset_index()
x = pd.read_csv(R / "atlas/tables/detections_genus_long.tsv", sep="\t", low_memory=False)
sa = pd.read_csv(R / "analysis_20261016/C_contam_misassign/tables/samples_all.tsv", sep="\t")
x = x[x.detected & x.taxon_name.isin(names.values()) & x.sample_code.isin(set(sa[sa.tissue == "healthy_foot"].sample_code))]
n_det = x.groupby("taxon_name").size()
reads = q.groupby("genus").agg(reads=("qid", "size"),
                               hit_megablast=("cat_megablast", lambda s: (s != "nohit").sum()),
                               hit_blastn=("cat_blastn", lambda s: (s != "nohit").sum()),
                               agree_megablast=("cat_megablast", lambda s: (s == "agree").sum()),
                               agree_blastn=("cat_blastn", lambda s: (s == "agree").sum()))
summ = pd.DataFrame({"detections": n_det,
                     "detections_with_blast_reads": det.groupby("genus").size(),
                     "confirmed_megablast": det.groupby("genus").megablast.sum(),
                     "confirmed_blastn": det.groupby("genus").blastn.sum()}).join(reads).fillna(0).astype(int)
summ.index.name = "genus"
summ.to_csv(BASE / "summary_megablast_vs_blastn.tsv", sep="\t")
pd.set_option("display.width", 200)
print(summ.to_string())
print()
print(pd.crosstab(q.cat_megablast, q.cat_blastn, margins=True).to_string())
print()
for col in ("megablast", "blastn"):
    print(col, u.groupby("genus")[col].value_counts().unstack(fill_value=0).to_string(), sep="\n")
