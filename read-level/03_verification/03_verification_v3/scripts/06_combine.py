#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 06_combine.py
# Purpose: Combine the three legs into the confirmation table (tier triple,
#          double or single) for every unit; refuses to run unless every leg is
#          complete.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/06_combine.py
# ------------------------------------------------------------------------------
"""06_combine.py — triple confirmation table for every (sample, taxon) unit.

Runs on slurm-406 when all three legs are harvested. Standard library only
(multiprocessing over samples). REFUSES (exit 2, nothing written) unless every
sample and every unit has all three legs present:
  Kraken2  kraken/<S>.kraken.done, report_check == match, k2check complete
  Kaiju    kaiju/<S>.kaiju.done, kaiju_check == match, pairs == refined pairs
  BLAST    every chunk of blast/chunks.txt has out/<chunk>.done, the query counts
           add up to queries.tsv, and every unit's drawn reads have a query id
An absent result is never read as a negative: every outcome is written out.

All taxids (Kraken2 2025 DB, Kaiju 2023 nodes.dmp, BLAST nt 2025 taxdb) are
resolved through ONE NCBI taxdump (taxonomy/CURRENT, merged.dmp applied) and
compared by lineage: a call agrees with unit T when T is in the call's lineage.
Arcobacteraceae (2808963, the atlas's merged genus entry) compares at family rank.

Per unit (see METHODS.md for the reasoning):
  kaiju  among the Kraken2 clade reads, those Kaiju resolved to the unit's rank
         (or inside T); agree = inside T.
         confirmed    agree >= 5 and agree / resolved >= 0.5
         disagrees    resolved >= 5 and agree / resolved < 0.5
         insufficient otherwise (Kaiju cannot resolve enough reads to that rank)
  blast  <= 20 drawn mate-1 reads; best hits = all hits at the read's max bitscore.
         Per read: agree (genus: a best hit inside T at >= 90% identity [user
         decision 2026-09-28]; species: a best hit
         inside T with pident >= 97 and >= 80% of the read aligned), nohit,
         uninformative (best hits do not resolve to the rank, e.g. 'uncultured
         bacterium'), far (best hit < close-pident or < 80% aligned) or
         disagree_close.
         confirmed     informative >= 5 and agree / informative >= 0.5
         no_hit        not confirmed and >= half the reads have no hit at all
                       (e-value 1e-5): nt has nothing related, or the reads are
                       not genuine sequence of any known organism
         no_close_hit  not confirmed, and nohit + uninformative + far >= half the
                       reads: nt has no close reference; NOT evidence against
         disagrees     otherwise (close hits to another taxon)
  tier   kraken always (it is the detection); + kaiju if confirmed; + blast if
         confirmed -> triple / double / single, legs spelled out.

Usage : python3 06_combine.py [--root ARCHIVE] [--jobs 16]
Output: verification_v3/confirmation/confirmation_long.tsv   one row per unit, all samples
        verification_v3/confirmation/per_sample/<S>.confirmation.tsv
        verification_v3/confirmation/blast_reads.tsv.gz      per BLASTed read: best hits
        verification_v3/confirmation/summary.tsv             tier x rank counts
        verification_v3/confirmation/params.json             thresholds, taxonomy, md5 of outputs
"""
from __future__ import annotations

import argparse
import glob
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
p.add_argument("--jobs", type=int, default=16)
p.add_argument("--min-agree", type=int, default=5, help="agreeing reads needed (Kaiju, BLAST)")
p.add_argument("--min-frac", type=float, default=0.5, help="agreeing share needed (Kaiju, BLAST)")
p.add_argument("--genus-close-pident", type=float, default=90.0,
               help="BLAST: best hit below this = no close reference in nt (genus units)")
p.add_argument("--species-pident", type=float, default=97.0, help="BLAST species agreement / closeness")
p.add_argument("--min-qcov", type=float, default=0.8, help="BLAST: aligned share of the read for a close hit")
args = p.parse_args()

V = f"{args.root}/verification_v3"
K, KJ, B, OUT = f"{V}/kraken", f"{V}/kaiju", f"{V}/blast", f"{V}/confirmation"
TAXDIR = f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip()


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- completeness gate
samples = [s for s in open(f"{V}/units/samples.txt").read().split() if s]
units = defaultdict(list)  # sample -> [(rank, taxid, name, reads, ra)]
with open(f"{V}/units/units.tsv") as fh:
    next(fh)
    for line in fh:
        s, rank, tid, name, n, ra = line.rstrip("\n").split("\t")
        units[s].append((rank, tid, name, int(n), float(ra)))
refined = {}
for s in samples:
    with open(f"{args.root}/results/04_refined/{s}.refine.stats.tsv") as fh:
        refined[s] = int(fh.read().split("\n")[1].split("\t")[3])

problems = []
for s in samples:
    if not os.path.isfile(f"{K}/{s}.kraken.done"):
        problems.append(f"kraken {s}: not done")
    elif open(f"{K}/{s}.report_check").read().strip() != "match":
        problems.append(f"kraken {s}: report mismatch")
    if not os.path.isfile(f"{KJ}/{s}.kaiju.done"):
        problems.append(f"kaiju {s}: not done")
    else:
        if open(f"{KJ}/{s}.kaiju_check").read().strip() != "match":
            problems.append(f"kaiju {s}: table mismatch")
        pairs = int(open(f"{KJ}/{s}.kaiju.counts.tsv").read().split("\n")[1].split("\t")[1])
        if pairs != refined[s]:
            problems.append(f"kaiju {s}: {pairs} pairs classified, {refined[s]} refined pairs")
chunks = [c for c in open(f"{B}/chunks.txt").read().split() if c] if os.path.isfile(f"{B}/chunks.txt") else []
if not chunks:
    problems.append("blast: no chunks (04_blast_prep.py not run)")
qid_of = {}
nq_total = 0
if chunks:
    with open(f"{B}/queries.tsv") as fh:
        next(fh)
        for line in fh:
            q, s, r, c = line.rstrip("\n").split("\t")
            qid_of[(s, r)] = q
    for c in chunks:
        d = f"{B}/out/{c}.done"
        if not os.path.isfile(d) or not os.path.isfile(f"{B}/out/{c}.tsv.gz"):
            problems.append(f"blast {c}: not done")
            continue
        nq_total += int(open(d).read().split("\n")[1].split("\t")[1])
    if not any(x.startswith("blast") for x in problems) and nq_total != len(qid_of):
        problems.append(f"blast: {nq_total} queries in done files, {len(qid_of)} in queries.tsv")
if problems:
    print(f"REFUSING: {len(problems)} missing or failed pieces (status.sh lists them all):", file=sys.stderr)
    print("  " + "\n  ".join(problems[:50]), file=sys.stderr)
    sys.exit(2)

# ---------------------------------------------------------------- taxonomy + BLAST
TX = vc.Taxonomy(TAXDIR)
best = {}      # qid -> (best_pident, best_qcov, [(taxid, pident, qcov)] at max bitscore)
hit_rows = defaultdict(list)
for c in chunks:
    with gzip.open(f"{B}/out/{c}.tsv.gz", "rt") as fh:
        for line in fh:
            q, acc, stax, pid, ln, ql, ev, bits = line.rstrip("\n").split("\t")
            hit_rows[q].append((float(bits), stax, float(pid), int(ln) / int(ql)))
for q, hs in hit_rows.items():
    top = max(h[0] for h in hs)
    b = []
    for bits, stax, pid, qc in hs:
        if bits == top:
            for t in stax.split(";"):
                rt = TX.resolve(t)
                if rt:
                    b.append((rt, pid, qc))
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


def blast_read(q, T, R, species, Ts):
    if q not in best:
        return "nohit", None
    bp, bq, hits = best[q]
    if species:
        agree = any(T in TX.lineage(t) and pi >= args.species_pident and qc >= args.min_qcov for t, pi, qc in hits)
    else:
        # user decision 2026-09-28: genus (and merged-family) agreement also needs
        # the agreeing best hit to be >= --genus-close-pident (90%) identical
        agree = any(pi >= args.genus_close_pident and not Ts.isdisjoint(TX.lineage(t)) for t, pi, _ in hits)
    if agree:
        return "agree", bp
    if not any(resolved_at(t, T, R) for t, _, _ in hits):
        return "uninformative", bp
    close = (args.species_pident if species else args.genus_close_pident)
    if bp < close or bq < args.min_qcov:
        return "far", bp
    return "disagree_close", bp


def one_sample(s):
    us = units.get(s, [])
    if not us:
        return s, [], []
    clades = vc.clade_taxids(f"{K}/{s}.report", [u[1] for u in us])
    k2 = {}
    with gzip.open(f"{K}/{s}.k2reads.tsv.gz", "rt") as fh:
        for line in fh:
            r, t = line.rstrip("\n").split("\t")
            k2[r] = t
    by_tax = defaultdict(list)
    for r, t in k2.items():
        by_tax[t].append(r)
    kj = {}
    with gzip.open(f"{KJ}/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            r, t = line.rstrip("\n").split("\t")
            if r in k2:
                kj[r] = t
    draws = defaultdict(list)
    with open(f"{K}/{s}.blastq.map.tsv") as fh:
        next(fh)
        for line in fh:
            _, rank, tid, r = line.rstrip("\n").split("\t")
            draws[(rank, tid)].append(r)
    rows, reads_out = [], []
    genus_clade = {u[1]: clades[u[1]] for u in us if u[0] == "genus"}
    for rank, tid, name, n_rep, ra in us:
        R = target_rank(rank, tid)
        T = TX.resolve(tid)
        species = rank == "species"
        cl = clades[tid]
        members = [r for t in cl for r in by_tax.get(t, ())]
        # Genus (family) units: NCBI may have moved some of the clade's species to
        # another genus since the Kraken2 DB was built (e.g. Moraxella osloensis ->
        # Faucicola osloensis). Those reads' current genus is the same organism
        # under its new name, so it also counts as agreement. Only genera that
        # hold >= 5% of the unit's reads are added (a handful of reads in one
        # moved strain, e.g. Psychromonas sp. KJ10-2 inside Pseudoalteromonas, is
        # not a rename of the unit). Species units compare by taxid (renames keep
        # the taxid; merged.dmp covers merged ids).
        Ts = {T} if T else set()
        if T and not species:
            moved = Counter()
            for t in cl:
                if by_tax.get(t):
                    g = TX.at_rank(t, R)
                    if g and T not in TX.lineage(t):
                        moved[g] += len(by_tax[t])
            Ts |= {g for g, n in moved.items() if n >= 0.05 * n_rep}
        if len(members) != n_rep:
            raise RuntimeError(f"{s} {rank}:{tid}: {len(members)} per-read vs {n_rep} in report")
        # ---- Kaiju
        k_cls = k_res = k_agree = k_compat = 0
        k_other = Counter()
        for r in members:
            c = kj.get(r)
            if c is None or c == "0":
                continue
            k_cls += 1
            lin = TX.lineage(c)
            if not lin or T is None:
                continue
            if not Ts.isdisjoint(lin) or c in TX.lineage(T):
                k_compat += 1
            if resolved_at(c, T, R):
                k_res += 1
                if not Ts.isdisjoint(lin):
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
        # User decision 2026-09-28: protein-level Kaiju rarely resolves species, so
        # at species rank Kaiju may confirm the species' GENUS instead (same
        # thresholds, same reads). Kraken2 and BLAST must still agree at species
        # rank. kaiju_level records which level carried the Kaiju leg.
        k_level = "species" if (species and k_status == "confirmed") else ("genus" if k_status == "confirmed" else "")
        kg_res = kg_agree = 0
        if species and k_status != "confirmed" and T is not None:
            G = TX.at_rank(T, "genus")
            if G:
                for r in members:
                    c = kj.get(r)
                    if c is None or c == "0" or not TX.lineage(c):
                        continue
                    if resolved_at(c, G, "genus"):
                        kg_res += 1
                        if G in TX.lineage(c):
                            kg_agree += 1
                if kg_agree >= args.min_agree and kg_agree / kg_res >= args.min_frac:
                    k_status, k_level = "confirmed_at_genus", "genus"
        # ---- BLAST
        cats, pids, b_other = Counter(), [], Counter()
        for r in draws[(rank, tid)]:
            q = qid_of[(s, r)]
            cat, bp = blast_read(q, T, R, species, Ts) if T else ("uninformative", None)
            cats[cat] += 1
            if bp is not None:
                pids.append(bp)
            if cat in ("disagree_close", "far") and q in best:
                labs = {label(t, R) for t, _, _ in best[q][2]}
                b_other["/".join(sorted(labs)[:2])] += 1
            reads_out.append((s, rank, tid, r, q, cat, bp))
        nq = sum(cats.values())
        n_hit = nq - cats["nohit"]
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
        legs = ["kraken"] + (["kaiju"] if k_status in ("confirmed", "confirmed_at_genus") else []) + (["blast"] if b_status == "confirmed" else [])
        rows.append(dict(
            sample=s, rank=rank, taxid=tid, kraken_name=name, ncbi_taxid=T or "", ncbi_name=TX.name.get(T or "", ""),
            compare_rank=R, also_accepted=";".join(sorted(TX.name.get(x, x) for x in Ts - {T})), kraken_reads=n_rep, rel_abundance=ra,
            kaiju_classified=k_cls, kaiju_resolved=k_res, kaiju_agree=k_agree,
            kaiju_agree_frac=k_frac, kaiju_compatible_frac=(k_compat / k_cls if k_cls else float("nan")),
            kaiju_top_other=", ".join(f"{k} {v}" for k, v in top2(k_other)), kaiju_status=k_status,
            kaiju_level=k_level, kaiju_genus_resolved=kg_res, kaiju_genus_agree=kg_agree,
            blast_queries=nq, blast_with_hit=n_hit, blast_informative=n_inf, blast_agree=cats["agree"],
            blast_agree_frac=b_frac, blast_far=cats["far"], blast_disagree_close=cats["disagree_close"],
            blast_uninformative=cats["uninformative"], blast_nohit=cats["nohit"],
            blast_median_pident=statistics.median(pids) if pids else float("nan"),
            blast_top_other=", ".join(f"{k} {v}" for k, v in top2(b_other)), blast_status=b_status,
            legs="+".join(legs), tier={3: "triple", 2: "double", 1: "single"}[len(legs)]))
    # species rows: the tier of the genus unit that holds them (consistency check)
    tier_of = {r["taxid"]: r["tier"] for r in rows if r["rank"] == "genus"}
    for r in rows:
        r["genus_unit_tier"] = ""
        if r["rank"] == "species":
            for g, cl in genus_clade.items():
                if r["taxid"] in cl:
                    r["genus_unit_tier"] = tier_of[g]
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
    cols = None
    long_rows = []
    with gzip.open(f"{OUT}/blast_reads.tsv.gz.tmp", "wt") as br:
        br.write("sample\trank\ttaxid\tread_id\tqid\tcategory\tbest_pident\tbest_hit_taxids\n")
        for s, rows, reads in results:
            for (s_, rank, tid, r, q, cat, bp) in reads:
                tx = ";".join(sorted({t for t, _, _ in best[q][2]})) if q in best else ""
                br.write(f"{s_}\t{rank}\t{tid}\t{r}\t{q}\t{cat}\t{fmt(bp) if bp is not None else 'NA'}\t{tx}\n")
            if rows:
                cols = cols or list(rows[0])
            long_rows += rows
            with open(f"{OUT}/per_sample/{s}.confirmation.tsv", "w") as fh:
                fh.write("\t".join(cols or ["sample"]) + "\n")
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
    summ = Counter((r["rank"], r["tier"], r["legs"], r["kaiju_status"], r["blast_status"]) for r in long_rows)
    with open(f"{OUT}/summary.tsv", "w") as fh:
        fh.write("rank\ttier\tlegs\tkaiju_status\tblast_status\tunits\n")
        for k, v in sorted(summ.items()):
            fh.write("\t".join(k) + f"\t{v}\n")
    params = vars(args) | dict(
        taxonomy=TAXDIR, taxonomy_md5=open(f"{TAXDIR}/MD5SUMS").read().split("\n")[:4],
        samples=len(samples), units=n_units, blast_queries=len(qid_of), blast_chunks=len(chunks),
        tiers={f"{a}:{b}": v for (a, b), v in Counter((r["rank"], r["tier"]) for r in long_rows).items()},
        outputs_md5={f: md5(f"{OUT}/{f}") for f in ("confirmation_long.tsv", "blast_reads.tsv.gz", "summary.tsv")},
        script_md5=md5(os.path.abspath(__file__)))
    json.dump(params, open(f"{OUT}/params.json", "w"), indent=2)
    print(open(f"{OUT}/summary.tsv").read())
