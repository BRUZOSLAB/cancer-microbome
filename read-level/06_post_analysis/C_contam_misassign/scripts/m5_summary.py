#!/usr/bin/env python
# ------------------------------------------------------------------------------
# m5_summary.py
# Purpose: one table of MAG quality and skani names (mags/mag_summary.tsv).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && python scripts/m5_summary.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/m5_summary.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""m5_summary.py - one table of MAG quality and skani names (mags/mag_summary.tsv).

Markers: a marker counts as present when its best tblastn hit covers >= 50% of the protein;
duplicated when >= 2 different contigs carry such a hit. rRNA: 16S / 23S present when a blastn
hit covers >= 50% of the reference gene (partial operons are common in short-read assemblies).
Naming rule (stated once): species = the GTDB r226 representative with ANI >= 95% and query
alignment fraction >= 50%; otherwise the genus of the best hit, with its ANI and AF.
"""
import os
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import pandas as pd

C = Path(__file__).resolve().parent.parent
M = C / "mags"
tax = pd.read_csv((os.environ.get("DB_DIR", "/slurm-databases") + "/GTDB_tk/r226/release226/taxonomy/bac120_taxonomy_r226_reps.tsv"), sep="\t",
                  header=None, names=["acc", "tax"])
tax["acc"] = tax.acc.str[3:]
tax = dict(zip(tax.acc, tax.tax))
groups = pd.read_csv(M / "groups.tsv", sep="\t")
rows = []
for g in groups.itertuples(index=False):
    D = M / g.group
    r = dict(group=g.group, taxon=g.taxon, samples=g.samples)
    if (D / "reads.tsv").exists():
        rd = pd.read_csv(D / "reads.tsv", sep="\t")
        r.update(target_pairs=int(rd.target_pairs.sum()), unclassified_pairs=int(rd.unclassified_pairs_taken.sum()))
    if (D / "bin_stats.tsv").exists():
        r.update(pd.read_csv(D / "bin_stats.tsv", sep="\t").iloc[0].drop("group").to_dict())
    mk = D / "markers.tblastn.tsv"
    if mk.exists() and mk.stat().st_size:
        b = pd.read_csv(mk, sep="\t", header=None, names=["q", "s", "pid", "len", "qlen", "e", "bits"])
        b = b[b.len >= 0.5 * b.qlen]
        mref = {"reni": "GCF_000018885.1", "lecl": "GCF_020097395.1"}.get(
            g.group, "GCF_000710775.1" if g.group.startswith("endo") else "GCF_000005845.2")
        nq = sum(1 for l in open(M / "markers" / f"{mref}.markers.faa") if l.startswith(">"))
        r["markers_total"] = nq
        per = b.groupby("q").s.nunique()
        r.update(markers_present=int((per >= 1).sum()), markers_duplicated=int((per >= 2).sum()),
                 marker_median_aa_identity=float(b.sort_values("bits").groupby("q").tail(1).pid.median()))
    rr = D / "rrna.blastn.tsv"
    if rr.exists():
        b = pd.read_csv(rr, sep="\t", header=None, names=["q", "s", "pid", "len", "qlen", "e", "bits"]) \
            if rr.stat().st_size else pd.DataFrame(columns=["q", "len", "qlen", "pid"])
        for k in ("16S", "23S"):
            x = b[(b.q == k)]
            r[f"{k}_best_cov"] = float((x.len / x.qlen).max()) if len(x) else 0.0
            r[f"{k}_best_pid"] = float(x.pid.max()) if len(x) else float("nan")
    sk = D / "skani_gtdb.tsv"
    if sk.exists() and sk.stat().st_size:
        s = pd.read_csv(sk, sep="\t")
        if len(s):
            s = s.sort_values("ANI", ascending=False)
            for i, t in enumerate(s.head(3).itertuples(index=False), 1):
                acc = Path(t.Ref_file).name.replace("_genomic.fna.gz", "")
                tx = tax.get(acc, "")
                r[f"gtdb_hit{i}"] = f"{tx.split(';s__')[-1] if tx else acc} ({acc}) ANI {t.ANI:.2f} AFq {t.Align_fraction_query:.1f} AFr {t.Align_fraction_ref:.1f}"
            t = s.iloc[0]
            acc = Path(t.Ref_file).name.replace("_genomic.fna.gz", "")
            tx = tax.get(acc, "")
            sp, gn = tx.split(";s__")[-1], tx.split(";g__")[-1].split(";")[0]
            fam = tx.split(";f__")[-1].split(";")[0]
            if t.ANI >= 95 and t.Align_fraction_query >= 50:
                r["name"] = f"{sp} (GTDB r226; ANI {t.ANI:.1f}%, AF {t.Align_fraction_query:.0f}%)"
            else:
                r["name"] = f"{gn} sp. (closest {sp}, ANI {t.ANI:.1f}%, AF {t.Align_fraction_query:.0f}%; family {fam})"
    else:
        r["name"] = "no skani hit (ANI < ~80% to every reference in the subset, or bin too small)"
    sn = D / "skani_ncbi.tsv"
    if sn.exists() and sn.stat().st_size:
        s = pd.read_csv(sn, sep="\t")
        if len(s):
            t = s.sort_values("ANI", ascending=False).iloc[0]
            r["ncbi_best"] = f"{t.Ref_name[:60]} ANI {t.ANI:.2f} AFq {t.Align_fraction_query:.1f}"
    rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(M / "mag_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120)
print(out.T.to_string())
