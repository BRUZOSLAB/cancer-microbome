#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 09_kaiju_host_noise.py
# Purpose: Which genera Kaiju makes out of pure cockle DNA, and which atlas
#          genera are compatible with that noise.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/09_kaiju_host_noise.py
# ------------------------------------------------------------------------------
"""09_kaiju_host_noise.py — which genera Kaiju makes out of pure cockle DNA.

The Kraken2 version is verification_v2/scripts/05_summarise.py (host_noise flag).
Same test for Kaiju, on its noise floor (08_kaiju_noise_floor.sbatch):

  host rate of genus G = Kaiju pairs called G in the escaped-host set / its pairs
                         (rule of three when unseen: 3 / pairs)
  per sample with >= 10 Kaiju-extra reads of G (the reads Kaiju adds to the atlas):
      ratio = Kaiju-extra reads of G / (host rate x the sample's refined pairs)
      (worst case: every refined read is host, as for Kraken2)
  call  absent_from_host_noise     G never called in the escaped or simulated set
        far_above_host_noise       >= 90% of those samples above 10x
        mostly_above_host_noise    >= 50% above 10x
        compatible_with_host_noise otherwise  -> atlas flag kaiju_host_noise

Genus assignment as everywhere: shared taxdump, Bacteria/Archaea/Viruses only,
Arcobacteraceae merged into 2808963.

Output: verification_v3/tables/kaiju_genera_vs_host_noise.tsv
        verification_v3/tables/kaiju_noise_floor.tsv   per set: pairs, microbial calls, floor
Usage : python3 09_kaiju_host_noise.py [ARCHIVE_ROOT]
"""
import gzip
import os
import sys
from collections import Counter, defaultdict
from statistics import median

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import v3common as vc  # noqa: E402

A = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v3"
TX = vc.Taxonomy(f"{V}/taxonomy/" + open(f"{V}/taxonomy/CURRENT").read().strip())
MICROBIAL = {"2", "2157", "10239"}
_g = {}


def genus(t):
    if t not in _g:
        lin = TX.lineage(t)
        _g[t] = None if not lin or MICROBIAL.isdisjoint(lin) else (
            vc.ARCO_FAMILY if vc.ARCO_FAMILY in lin else TX.at_rank(t, "genus"))
    return _g[t]


def gname(g):
    return "Arcobacteraceae" if g == vc.ARCO_FAMILY else TX.name.get(g, g)


noise, pairs, floor_rows = {}, {}, []
for s in ("escaped", "sim", "frags"):
    pairs[s] = int(open(f"{V}/noise_kaiju/{s}.counts.tsv").read().split("\n")[1].split("\t")[1])
    c, micro = Counter(), 0
    with gzip.open(f"{V}/noise_kaiju/{s}.kaiju.C.tsv.gz", "rt") as fh:
        for line in fh:
            t = line.rstrip("\n").split("\t")[1]
            lin = TX.lineage(t)
            if lin and not MICROBIAL.isdisjoint(lin):
                micro += 1
            g = genus(t)
            if g:
                c[g] += 1
    noise[s] = c
    floor_rows.append((s, pairs[s], micro, micro / pairs[s], sum(c.values())))

refined = {}
for s in open(f"{V}/units/samples.txt").read().split():
    with open(f"{A}/results/04_refined/{s}.refine.stats.tsv") as fh:
        refined[s] = int(fh.read().split("\n")[1].split("\t")[3])
extra = defaultdict(Counter)
with open(f"{V}/units/kaiju_extra_counts.tsv") as fh:
    next(fh)
    for line in fh:
        s, t, n = line.rstrip("\n").split("\t")
        g = genus(t)
        if g:
            extra[g][s] += int(n)

rows = []
for g, per in extra.items():
    n_esc, n_sim = noise["escaped"][g], noise["sim"][g]
    rate = max(n_esc, 3) / pairs["escaped"]
    ratios = [n / (rate * refined[s]) for s, n in per.items() if n >= 10]
    if not ratios:
        continue
    share = sum(r > 10 for r in ratios) / len(ratios)
    call = ("absent_from_host_noise" if n_esc + n_sim == 0 else "far_above_host_noise" if share >= 0.9
            else "mostly_above_host_noise" if share >= 0.5 else "compatible_with_host_noise")
    rows.append((gname(g), g, len(ratios), n_esc, n_sim, noise["frags"][g], n_esc / pairs["escaped"] * 1e6,
                 median(ratios), share, call))
rows.sort(key=lambda r: r[7])
os.makedirs(f"{V}/tables", exist_ok=True)
with open(f"{V}/tables/kaiju_genera_vs_host_noise.tsv", "w") as out:
    out.write("genus\ttaxid\tn_samples_ge10_extra\tescaped_host_pairs\tsim_host_pairs\tfrags_host\t"
              "host_rate_per_million\tmedian_obs_over_worstcase\tshare_samples_gt10x\tkaiju_host_noise_call\n")
    for r in rows:
        out.write("\t".join(f"{x:.4g}" if isinstance(x, float) else str(x) for x in r) + "\n")
with open(f"{V}/tables/kaiju_noise_floor.tsv", "w") as out:
    out.write("set\tpairs\tmicrobial_calls\tfloor_fraction\tgenus_resolved_calls\n")
    for r in floor_rows:
        out.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.4g}\t{r[4]}\n")
print(open(f"{V}/tables/kaiju_noise_floor.tsv").read())
print(Counter(r[9] for r in rows))
