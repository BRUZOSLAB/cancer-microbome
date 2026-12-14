# ------------------------------------------------------------------------------
# 00_select_samples.py
# Purpose: Pick the samples for the noise-floor and read-level checks.
# Inputs:  results/04_refined/*.refine.stats.tsv; results/05_kraken2; atlas
#          tables.
# Outputs: verification_v2/escaped_host.txt, readcheck.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/02_verification_v2/scripts/00_select_samples.py
# ------------------------------------------------------------------------------
"""Pick the samples for the noise-floor and read-level checks.

escaped_host.txt  one sample per country: the largest number of pairs removed by
                  the second host screen (pairs_after_fastp - pairs_after_host_v2).
                  These removed pairs are real cockle reads that escaped the V1.2
                  screen in run 1, i.e. the kind of read that can still leak.
readcheck.tsv     target<TAB>sample: for each target taxon, the 5 samples with most
                  clade reads at confidence 0.05 plus 5 random other samples where
                  it passes the atlas detection rule (>=10 reads and >=1%).
"""
import glob, os, random
import pandas as pd

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v2"
TARGETS = {  # name: NCBI taxid (clade)
    "Renibacterium": "1645",
    "Leclercia": "83654",
    "Arcobacteraceae": "2808963",
    "Vibrio": "662",            # positive control
    "Endozoicomonas": "305899",  # positive control
}
random.seed(20260926)

st = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob(f"{A}/results/04_refined/*.refine.stats.tsv"))
meta = pd.read_csv(f"{A}/results/09_tables/sample_metadata.tsv", sep="\t", usecols=["sample_code", "country_name"])
st = st.merge(meta, left_on="sample", right_on="sample_code")
st["removed"] = st.pairs_after_fastp - st.pairs_after_host_v2
esc = st.sort_values("removed", ascending=False).groupby("country_name").head(1)
esc["sample"].to_csv(f"{V}/escaped_host.txt", index=False, header=False)
print(esc[["sample", "country_name", "removed"]].to_string(index=False))

rows = []
for rep in sorted(glob.glob(f"{A}/results/05_kraken2/*.kraken2.report")):
    s = os.path.basename(rep).replace(".kraken2.report", "")
    tot = None; clade = {}
    for line in open(rep):
        f = line.rstrip("\n").split("\t")
        if f[4] == "2":
            tot = int(f[1])
        if f[4] in TARGETS.values():
            clade[f[4]] = int(f[1])
    for name, tid in TARGETS.items():
        n = clade.get(tid, 0)
        rows.append((name, s, n, n / tot if tot else 0))
d = pd.DataFrame(rows, columns=["target", "sample", "reads", "frac_of_bacteria"])
d.to_csv(f"{V}/target_counts.tsv", sep="\t", index=False)

pick = []
for name, g in d.groupby("target"):
    g = g.sort_values("reads", ascending=False)
    top = g.head(5)
    det = g[(g.reads >= 10) & (g.frac_of_bacteria >= 0.01) & ~g["sample"].isin(top["sample"])]
    rnd = det.sample(min(5, len(det)), random_state=1)
    for _, r in pd.concat([top, rnd]).iterrows():
        pick.append((name, r["sample"], int(r.reads), "top" if r["sample"] in set(top["sample"]) else "random"))
p = pd.DataFrame(pick, columns=["target", "sample", "reads", "why"])
p.to_csv(f"{V}/readcheck.tsv", sep="\t", index=False)
print(p.to_string(index=False))
