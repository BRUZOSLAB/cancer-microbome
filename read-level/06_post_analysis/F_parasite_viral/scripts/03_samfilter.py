#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 03_samfilter.py
# Purpose: Read minimap2 SAM (hits only, -N secondaries) from stdin for ONE
#          sample.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/F_parasite_viral" && python scripts/03_samfilter.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/F_parasite_viral/scripts/03_samfilter.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Read minimap2 SAM (hits only, -N secondaries) from stdin for ONE sample.

Writes one row per mate that has at least one panel alignment with query cover
>= 0.5 and identity >= 0.90 (loose prefilter; the stringent rule is applied later in
05_aggregate.py so thresholds stay in one place):

qname mate rlen entropy3 best_contig best_group best_species best_AS best_ident best_qcov
      n_groups_at_best best_decoy_AS best_overall_group best_pos seq

identity = 1 - NM / (M + I + D columns); query cover = aligned query bases / read length.
Usage: minimap2 ... | 03_samfilter.py OUT.tsv.gz
"""
import gzip, math, re, sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
out = gzip.open(sys.argv[1], "wt")
out.write("qname\tmate\trlen\tentropy3\tbest_contig\tbest_group\tbest_species\tbest_AS\tbest_ident\t"
          "best_qcov\tn_groups_at_best\tbest_decoy_AS\tbest_overall_group\tbest_pos\tseq\n")


def entropy3(s):
    c = Counter(s[i:i + 3] for i in range(len(s) - 2))
    n = sum(c.values())
    return -sum(v / n * math.log2(v / n) for v in c.values()) if n else 0.0


def flush(qname, recs):
    for mate in (1, 2):
        al = [r for r in recs if r["mate"] == mate]
        if not al:
            continue
        seq = next((r["seq"] for r in al if r["seq"] != "*"), "*")
        rlen = max(r["rlen"] for r in al)
        good = [r for r in al if r["qcov"] >= 0.5 and r["ident"] >= 0.90]
        tgt = [r for r in good if not r["decoy"]]
        if not tgt:
            continue
        best_all = max(al, key=lambda r: r["AS"])
        b = max(tgt, key=lambda r: r["AS"])
        groups = {r["group"] for r in good if r["AS"] == b["AS"]}
        dec = [r["AS"] for r in al if r["decoy"]]
        out.write(f"{qname}\t{mate}\t{rlen}\t{entropy3(seq) if seq != '*' else 0:.3f}\t{b['contig']}\t{b['group']}\t"
                  f"{b['species']}\t{b['AS']}\t{b['ident']:.4f}\t{b['qcov']:.3f}\t{len(groups)}\t"
                  f"{max(dec) if dec else -1}\t{best_all['group']}\t{b['pos']}\t{seq}\n")


cur, recs = None, []
for line in sys.stdin:
    if line[0] == "@":
        continue
    f = line.rstrip("\n").split("\t")
    flag = int(f[1])
    if flag & 4:
        continue
    q = f[0]
    if q != cur:
        if cur is not None:
            flush(cur, recs)
        cur, recs = q, []
    cig = CIG.findall(f[5])
    M = sum(int(n) for n, o in cig if o in "M=X")
    I = sum(int(n) for n, o in cig if o == "I")
    D = sum(int(n) for n, o in cig if o == "D")
    rlen = sum(int(n) for n, o in cig if o in "MIS=XH")
    tags = dict((t[:2], t[5:]) for t in f[11:])
    NM = int(tags.get("NM", 0))
    AS = int(tags.get("AS", 0))
    cols = M + I + D
    contig = f[2]
    group, _acc, species = contig.split("__")[:3]
    recs.append(dict(mate=1 if flag & 64 else (2 if flag & 128 else 1), contig=contig, group=group,
                     species=species, decoy=group == "decoy_host", AS=AS, pos=int(f[3]),
                     ident=1 - NM / cols if cols else 0.0, qcov=(M + I) / rlen if rlen else 0.0,
                     rlen=rlen, seq=f[9]))
if cur is not None:
    flush(cur, recs)
out.close()
