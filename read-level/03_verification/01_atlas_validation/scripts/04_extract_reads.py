# ------------------------------------------------------------------------------
# 04_extract_reads.py
# Purpose: Extract reads assigned (confidence 0) to the X. euvesicatoria and M.
#          tuberculosis complex subtrees, the rest of Xanthomonas, and random
#          high-level reads; record their confidence-0.1 fate; write mate-1
#          FASTA for BLAST.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/04_extract_reads.py
# ------------------------------------------------------------------------------
"""Extract read IDs by Kraken2 conf-0 assignment (whole report subtrees), record their conf-0.1 fate,
and write mate-1 FASTA for BLAST. Supersedes 04_extract_reads.sh (which matched only the species
taxid and missed reads assigned at pathovar/strain level).
Categories:
 XE   = subtree of Xanthomonas euvesicatoria (456327)
 Xoth = rest of Xanthomonas genus (338)
 MC   = subtree of Mycobacterium tuberculosis complex (77643; M. canetti 78331)
 HIGH = random 40 reads per sample assigned directly to root(1)/cellular organisms(131567)/Bacteria(2)
        (the reads Bracken redistributes down to species)
"""
import os
import gzip, random, subprocess, collections

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/atlas_validation"
B = (os.environ.get("CONDA_BASE", "/home/ahakimzadeh/miniforge3") + "/envs/cancer/bin")
SAMPLES = ["DNCE17_3646F", "EICE18_872F", "ECCE18_75M"]


def subtree(report, root):
    out, inside, d0 = set(), False, None
    for line in open(report):
        f = line.rstrip("\n").split("\t")
        name, tid = f[-1], f[4]
        depth = len(name) - len(name.lstrip(" "))
        if inside:
            if depth <= d0:
                inside = False
            else:
                out.add(tid)
                continue
        if tid == root:
            inside, d0 = True, depth
            out.add(tid)
    return out


random.seed(1)
summary = []
for s in SAMPLES:
    rep = f"{V}/kraken2/{s}.conf0.report"
    XE = subtree(rep, "456327")
    X = subtree(rep, "338") - XE
    MC = subtree(rep, "77643")
    HIGH = {"1", "131567", "2"}
    cats = collections.defaultdict(list)
    for line in gzip.open(f"{V}/kraken2/{s}.conf0.out.gz", "rt"):
        c, rid, tid = line.split("\t", 3)[:3]
        if c != "C":
            continue
        if tid in XE:
            cats["XE"].append(rid)
        elif tid in X:
            cats["Xoth"].append(rid)
        elif tid in MC:
            cats["MC"].append(rid)
        elif tid in HIGH:
            cats["HIGH_all"].append(rid)
    cats["HIGH"] = random.sample(cats["HIGH_all"], min(40, len(cats["HIGH_all"])))
    want = {r: k for k in ["XE", "Xoth", "MC", "HIGH"] for r in cats[k]}
    track = set(want) | set(cats["HIGH_all"])
    fate = {}
    for line in gzip.open(f"{V}/kraken2/{s}.conf0.1.out.gz", "rt"):
        c, rid, tid = line.split("\t", 3)[:3]
        if rid in track:
            fate[rid] = tid if c == "C" else "U"
    with open(f"{V}/blast/ids/{s}.reads.tsv", "w") as fh:
        fh.write("read_id\tcategory\tconf0.1_taxid\n")
        for r, k in want.items():
            fh.write(f"{r}\t{k}\t{fate.get(r, 'NA')}\n")
    for k in ["XE", "Xoth", "MC", "HIGH_all"]:
        n = len(cats[k])
        kept = sum(1 for r in cats[k] if fate.get(r, "U") != "U")
        summary.append((s, k, n, kept))
    with open(f"{V}/blast/ids/{s}.want.ids", "w") as fh:
        fh.write("\n".join(want) + "\n")
    fa = subprocess.run(
        f"{B}/seqkit grep -f {V}/blast/ids/{s}.want.ids {A}/results/04_dedup/{s}.nonhost_1.fastq.gz | {B}/seqkit fq2fa",
        shell=True, capture_output=True, text=True, check=True).stdout
    with open(f"{V}/blast/{s}.query.fa", "w") as fh:
        for line in fa.splitlines():
            if line.startswith(">"):
                rid = line[1:].split()[0]
                rid = rid[:-2] if rid.endswith("/1") else rid
                fh.write(f">{s}|{want.get(rid, '?')}|{rid}\n")
            else:
                fh.write(line + "\n")

with open(f"{V}/tables/extracted_reads_summary.tsv", "w") as fh:
    fh.write("sample\tcategory\treads_conf0\tstill_classified_conf0.1\n")
    for r in summary:
        fh.write("\t".join(map(str, r)) + "\n")
        print(*r)
