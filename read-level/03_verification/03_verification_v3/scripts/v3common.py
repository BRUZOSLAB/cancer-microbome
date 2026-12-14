# ------------------------------------------------------------------------------
# v3common.py
# Purpose: Shared code: the atlas detection rule, clade taxids from a Kraken 2
#          report, and the NCBI taxonomy used by every leg.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/03_verification_v3/scripts/v3common.py
# ------------------------------------------------------------------------------
"""Shared code for verification_v3 (triple confirmation). Standard library only,
so it runs with any python3 on any node (the cancer env has one).

  detections(report)      the atlas detection rule, copied from atlas/make_atlas.py
                          (load() + per_rank()), applied to one Kraken2 report
  clade_taxids(report, u) every taxid inside each unit's clade in that report
  Taxonomy(dir)           one NCBI taxdump (nodes, names, merged, delnodes) used to
                          resolve the taxids of all three legs; lineage comparison
                          by taxid, never by name

Kept deliberately identical to make_atlas.py where it copies it: if the atlas rule
changes, change it here too (01_units.py records the rule in units.params.json).
"""
from __future__ import annotations

import gzip
import os

# ---- atlas rule (atlas/make_atlas.py, v3) ------------------------------------
MIN_READS = 10
MIN_RA = 0.01                 # same for genus and species, genus-resolved denominator
ARCO_FAMILY = "2808963"       # Arcobacteraceae: its genus rows are merged into this entry
HOST_ARTEFACT = {"9606", "9605"}


def report_rows(path):
    """(depth, rank_code, taxid, name, clade_reads) per line of a Kraken2 report."""
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            name = f[5]
            yield len(name) - len(name.lstrip(" ")), f[3], f[4], name.strip(), int(f[1])


def detections(report):
    """Rows (rank, taxid, name, reads, rel_abundance, detected) exactly as the atlas
    builds them: genus rows (Arcobacteraceae genera replaced by the family clade,
    kept under rank 'genus' with taxid 2808963), species rows, Homo excluded, one
    denominator = sum of genus-rank rows."""
    rows, inside, d0 = [], False, 0
    for depth, rk, tid, name, n in report_rows(report):
        if inside and depth <= d0:
            inside = False
        if tid == ARCO_FAMILY:
            inside, d0 = True, depth
            if n > 0:
                rows.append(("genus", tid, "Arcobacteraceae", n))
            continue
        if inside and rk == "G":
            continue
        if rk in ("G", "S") and tid not in HOST_ARTEFACT and n > 0:
            rows.append(("genus" if rk == "G" else "species", tid, name, n))
    total = sum(r[3] for r in rows if r[0] == "genus")
    out = []
    for rank, tid, name, n in rows:
        ra = n / total if total else 0.0
        out.append((rank, tid, name, n, ra, n >= MIN_READS and ra >= MIN_RA))
    return out, total


def clade_taxids(report, unit_taxids):
    """{unit_taxid: set(taxids in its clade, itself included)} from the report tree.
    Uses the report (Kraken2's own taxonomy), so the clade read count equals the
    report's clade count exactly."""
    want = set(unit_taxids)
    out = {t: set() for t in want}
    open_units = []            # stack of (unit_taxid, depth)
    for depth, rk, tid, name, n in report_rows(report):
        while open_units and depth <= open_units[-1][1]:
            open_units.pop()
        for u, _ in open_units:
            out[u].add(tid)
        if tid in want:
            out[tid].add(tid)
            open_units.append((tid, depth))
    return out


# ---- taxonomy ----------------------------------------------------------------
class Taxonomy:
    """NCBI taxdump. resolve() follows merged.dmp; deleted or unknown ids -> None."""

    def __init__(self, d):
        self.parent, self.rank, self.name = {}, {}, {}
        with open(os.path.join(d, "nodes.dmp")) as fh:
            for line in fh:
                f = line.split("\t|\t", 3)
                self.parent[f[0]] = f[1]
                self.rank[f[0]] = f[2]
        with open(os.path.join(d, "names.dmp")) as fh:
            for line in fh:
                if "scientific name" in line:
                    f = line.split("\t|\t", 2)
                    self.name[f[0]] = f[1]
        self.merged = {}
        with open(os.path.join(d, "merged.dmp")) as fh:
            for line in fh:
                f = line.split("\t|\t")
                self.merged[f[0]] = f[1].split("\t")[0].strip()
        self._lin = {}

    def resolve(self, tid):
        tid = str(tid).strip()
        if tid in self.parent:
            return tid
        seen = 0
        while tid in self.merged and seen < 10:
            tid, seen = self.merged[tid], seen + 1
        return tid if tid in self.parent else None

    def lineage(self, tid):
        """Tuple of taxids from tid up to root (tid first); () if unresolved."""
        t = self.resolve(tid)
        if t is None:
            return ()
        if t in self._lin:
            return self._lin[t]
        lin, cur = [], t
        while True:
            lin.append(cur)
            p = self.parent.get(cur)
            if p is None or p == cur:
                break
            cur = p
        lin = tuple(lin)
        self._lin[t] = lin
        return lin

    def at_rank(self, tid, rank):
        for a in self.lineage(tid):
            if self.rank.get(a) == rank:
                return a
        return None

    def within(self, tid, target):
        """True if tid is target or a descendant of it (both resolved first)."""
        tg = self.resolve(target)
        return tg is not None and tg in self.lineage(tid)


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)
