# ------------------------------------------------------------------------------
# common.py
# Purpose: Shared helpers for B_negative_controls (read-only use of the project
#          tree).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/B_negative_controls" && python scripts/common.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/B_negative_controls/scripts/common.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Shared helpers for B_negative_controls (read-only use of the project tree).

Genus counting follows atlas/make_atlas.py exactly (copied logic, the file is not
modified or imported because importing it parses arguments and loads tables):
  - Kraken2: clade count of every rank-"G" row of the report, Homo (9605/9606)
    excluded; the Arcobacteraceae family clade (2808963) stands in for its genera.
  - Kaiju (verification_v3/scripts/01b_kaiju_units.py): Bacteria, Archaea, Viruses
    only; Arcobacteraceae merged; a read counts for the genus in its lineage.
  - Detection: reads >= 10 AND reads / genus-resolved microbial reads >= 0.01.
"""
from __future__ import annotations

import os
import sys

ROOT = os.environ.get("A_ROOT", os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"))
B = f"{ROOT}/analysis_20261016/B_negative_controls"
V3 = f"{ROOT}/verification_v3"
ARCO = "2808963"
HOST_ARTEFACT = {"9606", "9605"}
MIN_READS, MIN_RA = 10, 0.01
MICROBIAL = {"2", "2157", "10239"}


def kraken_report_genus(path: str) -> dict:
    """{genus_key: clade reads} from a Kraken2 report, as make_atlas.load() does."""
    out, inside, d0 = {}, False, 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            depth = len(f[5]) - len(f[5].lstrip(" "))
            if inside and depth <= d0:
                inside = False
            if f[4] == ARCO:
                inside, d0 = True, depth
                if int(f[1]) > 0:
                    out[ARCO] = int(f[1])
                continue
            if inside and f[3] == "G":
                continue
            if f[3] == "G" and f[4] not in HOST_ARTEFACT and int(f[1]) > 0:
                out[f[4]] = int(f[1])
    return out


def kraken_report_tree(path: str):
    """parent, rank code, name and clade reads for every taxid in a report."""
    parent, rank, name, clade, stack = {}, {}, {}, {}, []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            nm = f[5]
            depth = (len(nm) - len(nm.lstrip(" "))) // 2
            tid = f[4]
            rank[tid], name[tid], clade[tid] = f[3], nm.strip(), int(f[1])
            if tid == "0":
                continue
            del stack[depth:]
            parent[tid] = stack[-1] if stack else None
            stack.append(tid)
    return parent, rank, name, clade


def kraken_read_keys(parent: dict, rank: dict):
    """taxid -> (genus_key or None, domain taxid or None) following the atlas rule."""
    cache = {}

    def key(t):
        if t in cache:
            return cache[t]
        lin, cur = [], t
        while cur is not None:
            lin.append(cur)
            cur = parent.get(cur)
        if ARCO in lin:
            g = ARCO
        else:
            g = next((a for a in lin if rank.get(a) == "G"), None)
            if g in HOST_ARTEFACT:
                g = None
        dom = next((a for a in lin if rank.get(a) == "D"), None)
        cache[t] = (g, dom)
        return cache[t]
    return key


def taxonomy():
    sys.path.insert(0, f"{V3}/scripts")
    import v3common as vc  # read-only import of the project's taxdump helper
    d = f"{V3}/taxonomy/" + open(f"{V3}/taxonomy/CURRENT").read().strip()
    return vc.Taxonomy(d)


def kaiju_key_fn(TX):
    """taxid -> (genus_key or None, microbial bool, domain) as in 01b_kaiju_units.py."""
    cache = {}

    def key(t):
        if t in cache:
            return cache[t]
        lin = TX.lineage(t)
        if not lin:
            cache[t] = (None, False, None)
        elif MICROBIAL.isdisjoint(lin):
            cache[t] = (None, False, "2759" if "2759" in lin else "other")
        else:
            dom = next(d for d in ("2", "2157", "10239") if d in lin)
            g = ARCO if ARCO in lin else TX.at_rank(t, "genus")
            cache[t] = (g, True, dom)
        return cache[t]
    return key
