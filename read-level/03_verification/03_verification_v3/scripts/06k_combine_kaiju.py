#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06k_combine_kaiju.py
# Purpose: Combine the three legs for the Kaiju-only units, with the thresholds
#          of 06_combine.py.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/06k_combine_kaiju.py
# ------------------------------------------------------------------------------
"""06k_combine_kaiju.py — three legs for every Kaiju-only unit, on Kaiju's own reads.

The mirror image of 06_combine.py. There, Kraken2 is the detection and Kaiju and
BLAST check its reads. Here, a unit is a taxon Kaiju detects under the atlas rule
(units/kaiju_only_units.tsv) that Kraken2 does not detect in that sample; Kaiju is
the detection and Kraken2 and BLAST check Kaiju's reads. The thresholds are the
same as 06_combine.py's (defaults below, recorded in params.json), so a record is
judged the same way whichever method found it.

  kraken  among the unit's Kaiju reads, Kraken2's per-read calls (02k) resolved to
          the unit's rank (or inside T); agree = inside T.
            confirmed     agree >= 5 and agree / resolved >= 0.5
            disagrees     resolved >= 5 and agree / resolved < 0.5
            insufficient  otherwise (mostly: Kraken2 left the reads unclassified,
                          which is why Kaiju alone found the taxon)
  blast   <= 20 drawn mate-1 reads against nt; per-read and per-unit rules exactly
          as 06_combine.py (genus: a best hit inside T at >= 90%; species: >= 97%
          over >= 80% of the read; no_hit / no_close_hit are not evidence against)
  tier    kaiju always (it is the detection); + kraken if confirmed; + blast if
          confirmed -> triple / double / single

Kaiju-only units need no confirmation to enter the atlas (user decision 2026-10-05:
Kaiju exists to find what Kraken2 misses). The tier is evidence shown beside them.

Usage : python3 06k_combine_kaiju.py [--root ARCHIVE] [--jobs 8]
Output: verification_v3/confirmation_kaiju/{confirmation_long.tsv, per_sample/,
        blast_reads.tsv.gz, summary.tsv, params.json}
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import statistics
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("--root", default=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
p.add_argument("--jobs", type=int, default=8)
p.add_argument("--min-agree", type=int, default=5)
p.add_argument("--min-frac", type=float, default=0.5)
p.add_argument("--genus-close-pident", type=float, default=90.0)
p.add_argument("--species-pident", type=float, default=97.0)
p.add_argument("--min-qcov", type=float, default=0.8)
args = p.parse_args()

V = f"{args.root}/verification_v3"
KD, B, OUT = f"{V}/kaiju_draw", f"{V}/blast_kaiju", f"{V}/confirmation_kaiju"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- completeness gate
samples = [s for s in open(f"{V}/units/kaiju_only_samples.txt").read().split() if s]
units = defaultdict(list)
with open(f"{V}/units/kaiju_only_units.tsv") as fh:
    next(fh)
    for line in fh:
        s, rank, tid, name, n, ra = line.rstrip("\n").split("\t")
        units[s].append((rank, tid, name, int(n), float(ra)))
problems = []
for s in samples:
    if not os.path.isfile(f"{KD}/{s}.kdraw.done"):
        problems.append(f"draw {s}: not done")
    elif open(f"{KD}/{s}.report_check").read().strip() != "match":
        problems.append(f"draw {s}: Kraken2 report mismatch")
chunks = [c for c in open(f"{B}/chunks.txt").read().split() if c] if os.path.isfile(f"{B}/chunks.txt") else []
if not chunks:
    problems.append("blast_kaiju: no chunks (04k_blast_prep.py not run)")
qid_of, nq_total = {}, 0
if chunks:
    with open(f"{B}/queries.tsv") as fh:
        next(fh)
        for line in fh:
            q, s, r, _c = line.rstrip("\n").split("\t")
            qid_of[(s, r)] = q
    for c in chunks:
        d = f"{B}/out/{c}.done"
        if not os.path.isfile(d) or not os.path.isfile(f"{B}/out/{c}.tsv.gz"):
            problems.append(f"blast_kaiju {c}: not done")
            continue
        nq_total += int(open(d).read().split("\n")[1].split("\t")[1])
    if not any(x.startswith("blast") for x in problems) and nq_total != len(qid_of):
        problems.append(f"blast_kaiju: {nq_total} queries in done files, {len(qid_of)} in queries.tsv")
if problems:
    print(f"REFUSING: {len(problems)} missing or failed pieces:", file=sys.stderr)
    print("  " + "\n  ".join(problems[:50]), file=sys.stderr)
    sys.exit(2)

# ---------------------------------------------------------------- taxonomy + BLAST
TX = vc.Taxonomy(TAXDIR)
best, hit_rows = {}, defaultdict(list)
for c in chunks:
    with gzip.open(f"{B}/out/{c}.tsv.gz", "rt") as fh:
        for line in fh:
            q, _acc, stax, pid, ln, ql, _ev, bits = line.rstrip("\n").split("\t")
            hit_rows[q].append((float(bits), stax, float(pid), int(ln) / int(ql)))
for q, hs in hit_rows.items():
    top = max(h[0] for h in hs)
    b = [(rt, pid, qc) for bits, stax, pid, qc in hs if bits == top
         for rt in (TX.resolve(t) for t in stax.split(";")) if rt]
    tops = [h for h in hs if h[0] == top]
    best[q] = (max(h[2] for h in tops), max(h[3] for h in tops), b)
del hit_rows


def target_rank(rank, tid):
    if tid == vc.ARCO_FAMILY:
        return "family"
    return "genus" if rank == "genus" else "species"


def resolved_at(call, T, R):
    lin = TX.lineage(call)
    return bool(lin) and (T in lin or any(TX.rank.get(a) == R for a in lin))


def label(call, R):
    a = TX.at_rank(call, R)
    return TX.name.get(a, "?") if a else TX.name.get(TX.resolve(call) or "", "?")


def blast_read(q, T, R, species):
    """Per-read BLAST category; the rules of 06_combine.py.blast_read."""
    if q not in best:
        return "nohit", None
    bp, bq, hits = best[q]
    if species:
        agree = any(T in TX.lineage(t) and pi >= args.species_pident and qc >= args.min_qcov for t, pi, qc in hits)
    else:
        agree = any(pi >= args.genus_close_pident and T in TX.lineage(t) for t, pi, _ in hits)
    if agree:
        return "agree", bp
    if not any(resolved_at(t, T, R) for t, _, _ in hits):
        return "uninformative", bp
    close = args.species_pident if species else args.genus_close_pident
    if bp < close or bq < args.min_qcov:
        return "far", bp
    return "disagree_close", bp


def one_sample(s):
    us = units.get(s, [])
    kaiju_of, kraken_of = {}, {}
    with gzip.open(f"{KD}/{s}.kk2reads.tsv.gz", "rt") as fh:
        for line in fh:
            r, kj, k2 = line.rstrip("\n").split("\t")
            kaiju_of[r], kraken_of[r] = kj, k2
    by_kaiju = defaultdict(list)
    for r, t in kaiju_of.items():
        by_kaiju[t].append(r)
    draws = defaultdict(list)
    with open(f"{KD}/{s}.blastq.map.tsv") as fh:
        next(fh)
        for line in fh:
            _, rank, tid, r = line.rstrip("\n").split("\t")
            draws[(rank, tid)].append(r)
    rows, reads_out = [], []
    for rank, tid, name, n_unit, ra in us:
        R = target_rank(rank, tid)
        T = TX.resolve(tid) or tid
        species = rank == "species"
        members = [r for t, rs in by_kaiju.items() if T in TX.lineage(t) for r in rs]
        if len(members) != n_unit:
            raise RuntimeError(f"{s} {rank}:{tid}: {len(members)} Kaiju reads vs {n_unit} in the unit list")
        # ---- Kraken2 on Kaiju's reads
        k_cls = k_res = k_agree = k_compat = 0
        k_other = Counter()
        for r in members:
            c = kraken_of[r]
            if c == "0":
                continue
            k_cls += 1
            lin = TX.lineage(c)
            if not lin:
                continue
            if T in lin or TX.resolve(c) in TX.lineage(T):
                k_compat += 1
            if resolved_at(c, T, R):
                k_res += 1
                if T in lin:
                    k_agree += 1
                else:
                    k_other[label(c, R)] += 1
        k_frac = k_agree / k_res if k_res else float("nan")
        if k_agree >= args.min_agree and k_frac >= args.min_frac:
            k_status = "confirmed"
        elif k_res >= args.min_agree and k_frac < args.min_frac:
            k_status = "disagrees"
        else:
            k_status = "insufficient"
        # ---- BLAST
        cats, pids, b_other = Counter(), [], Counter()
        for r in draws[(rank, tid)]:
            q = qid_of[(s, r)]
            cat, bp = blast_read(q, T, R, species)
            cats[cat] += 1
            if bp is not None:
                pids.append(bp)
            if cat in ("disagree_close", "far") and q in best:
                b_other["/".join(sorted({label(t, R) for t, _, _ in best[q][2]})[:2])] += 1
            reads_out.append((s, rank, tid, r, q, cat, bp))
        nq = sum(cats.values())
        n_inf = cats["agree"] + cats["far"] + cats["disagree_close"]
        b_frac = cats["agree"] / n_inf if n_inf else float("nan")
        if n_inf >= args.min_agree and b_frac >= args.min_frac:
            b_status = "confirmed"
        elif cats["nohit"] >= 0.5 * nq:
            b_status = "no_hit"
        elif cats["nohit"] + cats["uninformative"] + cats["far"] >= 0.5 * nq:
            b_status = "no_close_hit"
        else:
            b_status = "disagrees"
        legs = ["kaiju"] + (["kraken"] if k_status == "confirmed" else []) + (["blast"] if b_status == "confirmed" else [])
        rows.append(dict(
            sample=s, rank=rank, taxid=tid, ncbi_name=TX.name.get(T, name), compare_rank=R, detected_by="kaiju",
            kaiju_reads=n_unit, kaiju_rel_abundance=ra,
            kraken_classified=k_cls, kraken_resolved=k_res, kraken_agree=k_agree, kraken_agree_frac=k_frac,
            kraken_compatible_frac=(k_compat / k_cls if k_cls else float("nan")),
            kraken_top_other=", ".join(f"{k} {v}" for k, v in top2(k_other)), kraken_status=k_status,
            blast_queries=nq, blast_with_hit=nq - cats["nohit"], blast_informative=n_inf, blast_agree=cats["agree"],
            blast_agree_frac=b_frac, blast_far=cats["far"], blast_disagree_close=cats["disagree_close"],
            blast_uninformative=cats["uninformative"], blast_nohit=cats["nohit"],
            blast_median_pident=statistics.median(pids) if pids else float("nan"),
            blast_top_other=", ".join(f"{k} {v}" for k, v in top2(b_other)), blast_status=b_status,
            legs="+".join(legs), tier={3: "triple", 2: "double", 1: "single"}[len(legs)]))
    return s, rows, reads_out


def top2(counter):
    """The two most frequent labels; ties broken by name, so reruns print the same."""
    return sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:2]


def fmt(v):
    if isinstance(v, float):
        return "NA" if v != v else f"{v:.4g}"
    return str(v)


if __name__ == "__main__":
    os.makedirs(f"{OUT}/per_sample", exist_ok=True)
    with Pool(args.jobs) as pool:
        results = pool.map(one_sample, samples, chunksize=4)
    cols = next(list(rows[0]) for _, rows, _ in results if rows)
    long_rows = []
    with gzip.open(f"{OUT}/blast_reads.tsv.gz.tmp", "wt") as br:
        br.write("sample\trank\ttaxid\tread_id\tqid\tcategory\tbest_pident\tbest_hit_taxids\n")
        for s, rows, reads in results:
            for (s_, rank, tid, r, q, cat, bp) in reads:
                tx = ";".join(sorted({t for t, _, _ in best[q][2]})) if q in best else ""
                br.write(f"{s_}\t{rank}\t{tid}\t{r}\t{q}\t{cat}\t{fmt(bp) if bp is not None else 'NA'}\t{tx}\n")
            long_rows += rows
            with open(f"{OUT}/per_sample/{s}.confirmation.tsv", "w") as fh:
                fh.write("\t".join(cols) + "\n")
                for r in rows:
                    fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")
    os.replace(f"{OUT}/blast_reads.tsv.gz.tmp", f"{OUT}/blast_reads.tsv.gz")
    n_units = sum(len(v) for v in units.values())
    if len(long_rows) != n_units:
        sys.exit(f"REFUSING: {len(long_rows)} rows for {n_units} units")
    with open(f"{OUT}/confirmation_long.tsv.tmp", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in long_rows:
            fh.write("\t".join(fmt(r[c]) for c in cols) + "\n")
    os.replace(f"{OUT}/confirmation_long.tsv.tmp", f"{OUT}/confirmation_long.tsv")
    summ = Counter((r["rank"], r["tier"], r["legs"], r["kraken_status"], r["blast_status"]) for r in long_rows)
    with open(f"{OUT}/summary.tsv", "w") as fh:
        fh.write("rank\ttier\tlegs\tkraken_status\tblast_status\tunits\n")
        for k, v in sorted(summ.items()):
            fh.write("\t".join(k) + f"\t{v}\n")
    params = vars(args) | dict(
        taxonomy=TAXDIR, taxonomy_md5=open(f"{TAXDIR}/MD5SUMS").read().split("\n")[:4],
        samples=len(samples), units=n_units, blast_queries=len(qid_of), blast_chunks=len(chunks),
        tiers={f"{a}:{b}": v for (a, b), v in sorted(Counter((r["rank"], r["tier"]) for r in long_rows).items())},
        unit_list_md5=md5(f"{V}/units/kaiju_only_units.tsv"),
        outputs_md5={f: md5(f"{OUT}/{f}") for f in ("confirmation_long.tsv", "blast_reads.tsv.gz", "summary.tsv")},
        script_md5=md5(os.path.abspath(__file__)))
    json.dump(params, open(f"{OUT}/params.json", "w"), indent=2)
    print(open(f"{OUT}/summary.tsv").read())
