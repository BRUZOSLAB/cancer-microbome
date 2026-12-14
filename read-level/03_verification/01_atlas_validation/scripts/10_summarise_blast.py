# ------------------------------------------------------------------------------
# 10_summarise_blast.py
# Purpose: Best megablast hit per read, summarized by read category.
# Inputs:  atlas_validation/blast/query_all.{fa,megablast.tsv}.
# Outputs: atlas_validation/tables/blast_summary.tsv, blast_best_hits.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/10_summarise_blast.py
# ------------------------------------------------------------------------------
"""Best megablast hit per read -> category summary.
Best hit = highest bitscore; ties resolved by majority genus among tied hits.
'good hit' = pident >= 97 and aligned length >= 0.8*qlen."""
import os
import pandas as pd, collections

V = (os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/atlas_validation")
cols = "qseqid sacc staxids sscinames sskingdoms pident length qlen evalue bitscore".split()
b = pd.read_csv(f"{V}/blast/query_all.megablast.tsv", sep="\t", names=cols, dtype={"staxids": str})
q = [l[1:].strip() for l in open(f"{V}/blast/query_all.fa") if l.startswith(">")]
b["genus"] = b.sscinames.str.split().str[0]
rows = []
for qid in q:
    s, cat, rid = qid.split("|")
    h = b[b.qseqid == qid]
    if h.empty:
        rows.append(dict(sample=s, category=cat, read=rid, best="NO_HIT", genus="NO_HIT", kingdom="NO_HIT",
                         pident=None, alen=None, qlen=None, good=False))
        continue
    top = h[h.bitscore == h.bitscore.max()]
    g = collections.Counter(top.genus).most_common(1)[0][0]
    t = top[top.genus == g].iloc[0]
    rows.append(dict(sample=s, category=cat, read=rid, best=t.sscinames, genus=g, kingdom=t.sskingdoms,
                     pident=t.pident, alen=t.length, qlen=t.qlen,
                     good=bool(t.pident >= 97 and t.length >= 0.8 * t.qlen)))
r = pd.DataFrame(rows)
r.to_csv(f"{V}/tables/blast_best_hits.tsv", sep="\t", index=False)


def cls(row):
    if row.genus == "NO_HIT":
        return "no_hit"
    if row.genus == "Cerastoderma":
        return "cockle"
    if row.kingdom == "Eukaryota":
        return "other_eukaryote"
    if row.kingdom == "Viruses":
        return "virus"
    return "bacteria/archaea"


r["class"] = r.apply(cls, axis=1)
out = []
for cat, d in r.groupby("category"):
    n = len(d)
    rec = dict(category=cat, n=n)
    for c in ["no_hit", "cockle", "other_eukaryote", "virus", "bacteria/archaea"]:
        rec[c] = (d["class"] == c).sum()
    rec["good_hits(>=97%id,>=80%len)"] = d.good.sum()
    rec["median_pident"] = d.pident.median()
    rec["median_alen"] = d.alen.median()
    rec["top_best_genera"] = "; ".join(f"{k}:{v}" for k, v in d.genus.value_counts().head(6).items())
    out.append(rec)
o = pd.DataFrame(out)
o.to_csv(f"{V}/tables/blast_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
print(o.to_string(index=False))
