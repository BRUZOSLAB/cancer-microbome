# ------------------------------------------------------------------------------
# clade_ids.py
# Purpose: Helper for 03_readcheck.sbatch: print every taxid inside each target
#          clade of a Kraken 2 report.
# Inputs:  A Kraken 2 report (argument).
# Outputs: target<TAB>taxid on stdout.
# Run:     python read-level/03_verification/02_verification_v2/scripts/clade_ids.py <sample.kraken2.report>
# ------------------------------------------------------------------------------
"""Print target<TAB>taxid for every taxid inside each target clade of a Kraken2 report."""
import sys

TARGETS = {"1645": "Renibacterium", "83654": "Leclercia", "2808963": "Arcobacteraceae",
           "662": "Vibrio", "305899": "Endozoicomonas"}
inside, d0 = None, None
for line in open(sys.argv[1]):
    f = line.rstrip("\n").split("\t")
    name, tid = f[-1], f[4]
    depth = len(name) - len(name.lstrip(" "))
    if inside and depth <= d0:
        inside = None
    if inside:
        print(f"{inside}\t{tid}")
    elif tid in TARGETS:
        inside, d0 = TARGETS[tid], depth
        print(f"{inside}\t{tid}")
