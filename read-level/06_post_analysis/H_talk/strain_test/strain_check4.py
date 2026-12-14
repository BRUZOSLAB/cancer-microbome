#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# strain_check4.py
# Purpose: unique-site check of the key strain comparisons, with an own pileup
#          parser instead of samtools consensus.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python strain_test/strain_check4.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/strain_test/strain_check4.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""strain_check4.py - unique-site check of the key strain comparisons, with an own pileup parser instead of samtools consensus.

Each pool is one whole country-year (halves a and b joined). A site counts when both pools have at least 2 reads and one base at
>= 90%. Sites are unique, unlike the summed half-pool comparisons in strain_distance2.tsv, whose rates are still valid.
"""
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
INDEL = re.compile(r"[+-](\d+)")
PAIRS = [("acin_beijerinckii", "Spain_2018", "Morocco_2018"), ("acin_beijerinckii", "Spain_2017", "Spain_2018"),
         ("steno_nematodicola", "Spain_2018", "Morocco_2018"), ("steno_nematodicola", "Spain_2018", "Portugal_2017"), ("steno_nematodicola", "Spain_2018", "UnitedKingdom_2017"),
         ("steno_nematodicola", "Spain_2017", "Spain_2018"), ("pseu_fulva", "Spain_2018", "Morocco_2018"), ("pseu_fulva", "Ireland_2019", "Spain_2018"),
         ("steno", "France_2017", "Portugal_2017"), ("steno", "Portugal_2017", "UnitedKingdom_2017"), ("steno", "France_2017", "Spain_2018"),
         ("reni", "Ireland_2019", "Norway_2019"), ("reni", "Spain_2017", "Spain_2018"), ("reni", "Norway_2017", "Norway_2019"),
         ("ctl_vibr_splendidus", "Morocco_2018", "UnitedKingdom_2017"), ("ctl_vibr_splendidus", "Norway_2017", "UnitedKingdom_2017"), ("ctl_tena_soleae", "Morocco_2018", "UnitedKingdom_2017")]


def counts(s, r):
    c = {"A": 0, "C": 0, "G": 0, "T": 0}
    i, n = 0, len(s)
    while i < n:
        x = s[i]
        if x == "^":
            i += 2
            continue
        if x in "+-":
            m = INDEL.match(s, i)
            i = m.end() + int(m.group(1))
            continue
        if x in ".,":
            c[r] += 1
        elif x.upper() in c:
            c[x.upper()] += 1
        i += 1
    return c


def call(c):
    t = sum(c.values())
    if t < 2:
        return None
    b = max(c, key=c.get)
    return b if c[b] >= 0.9 * t else None


fai = [l.split("\t")[:2] for l in open(HERE / "refs3.fa.fai")]
print("ref\tpool_1\tpool_2\tunique_sites\tdiff\tper_kb\tper_cent_identity", flush=True)
for ref, a, b in PAIRS:
    bed = HERE / f"chk_{ref}.bed"
    bed.write_text("".join(f"{n}\t0\t{v}\n" for n, v in fai if n.split("|")[0] == ref))
    bams = [str(HERE / f"merged3/{p}.{h}.bam") for p in (a, b) for h in ("a", "b")]
    p = subprocess.Popen(["samtools", "mpileup", "-f", str(HERE / "refs3.fa"), "-l", str(bed), "-q", "30", "-Q", "20", "-B"] + bams, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    sites = diff = skipped = 0
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        if len(f) < 15:
            skipped += 1
            continue
        r = f[2].upper()
        if r not in "ACGT":
            continue
        c1, c2 = counts(f[4], r), counts(f[7], r)
        c3, c4 = counts(f[10], r), counts(f[13], r)
        x = call({k: c1[k] + c2[k] for k in c1})
        y = call({k: c3[k] + c4[k] for k in c3})
        if x and y:
            sites += 1
            diff += x != y
    p.wait()
    pk = 1000 * diff / sites if sites else float("nan")
    print(f"{ref}\t{a}\t{b}\t{sites}\t{diff}\t{pk:.4f}\t{100 - pk / 10:.4f}\tskipped={skipped}", flush=True)
