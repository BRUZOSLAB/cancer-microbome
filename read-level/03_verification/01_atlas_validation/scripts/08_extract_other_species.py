# ------------------------------------------------------------------------------
# 08_extract_other_species.py
# Purpose: Second BLAST query set: up to 15 mate-1 reads per species per foot
#          sample for 12 other high-prevalence foot species.
# Inputs:  atlas_validation/kraken2/*.conf0.out.gz; 04_extract_reads.py
#          (imported).
# Outputs: atlas_validation/blast/<sample>.other.query.fa;
#          tables/extracted_other_species_summary.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/08_extract_other_species.py
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/atlas_validation/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
"""Second BLAST query set: up to 15 mate-1 reads per species per foot sample for the other high-prevalence
foot 'species' (Kraken2 conf 0 subtree of each species taxid), plus their conf-0.1 fate."""
import os
import gzip, random, subprocess, collections, importlib.util

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/atlas_validation"
B = (os.environ.get("CONDA_BASE", "/home/ahakimzadeh/miniforge3") + "/envs/cancer/bin")
spec = importlib.util.spec_from_file_location("x", f"{V}/scripts/04_extract_reads.py")
SPECIES = {  # label: taxid
    "Bordetella_spN": "1746199", "Dyella_BiH032": "3075430", "Obesumbacterium": "82983",
    "Bernardetia_OM2101": "3344876", "Chlorogloeopsis": "1124", "Cutibacterium_acnes": "1747",
    "Pxanthomonas_daej": "266062", "Brucella_pseudogrig": "419475", "Methanosarcina_mazei": "2209",
    "Buchnera": "9", "Piscirickettsia": "1238", "Vibrio_splendidus": "29497",
}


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


random.seed(2)
summary = []
for s in ["DNCE17_3646F", "EICE18_872F"]:
    rep = f"{V}/kraken2/{s}.conf0.report"
    t2lab = {}
    for lab, tid in SPECIES.items():
        for t in subtree(rep, tid):
            t2lab[t] = lab
    hits = collections.defaultdict(list)
    for line in gzip.open(f"{V}/kraken2/{s}.conf0.out.gz", "rt"):
        c, rid, tid = line.split("\t", 3)[:3]
        if c == "C" and tid in t2lab:
            hits[t2lab[tid]].append(rid)
    want = {}
    for lab, ids in hits.items():
        for r in random.sample(ids, min(15, len(ids))):
            want[r] = lab
    allids = {r for ids in hits.values() for r in ids}
    fate = {}
    for line in gzip.open(f"{V}/kraken2/{s}.conf0.1.out.gz", "rt"):
        c, rid, tid = line.split("\t", 3)[:3]
        if rid in allids:
            fate[rid] = c
    for lab in SPECIES:
        ids = hits.get(lab, [])
        summary.append((s, lab, len(ids), sum(fate.get(r) == "C" for r in ids)))
    with open(f"{V}/blast/ids/{s}.other.ids", "w") as fh:
        fh.write("\n".join(want) + "\n")
    fa = subprocess.run(
        f"{B}/seqkit grep -f {V}/blast/ids/{s}.other.ids {A}/results/04_dedup/{s}.nonhost_1.fastq.gz | {B}/seqkit fq2fa",
        shell=True, capture_output=True, text=True, check=True).stdout
    with open(f"{V}/blast/{s}.other.query.fa", "w") as fh:
        for line in fa.splitlines():
            if line.startswith(">"):
                rid = line[1:].split()[0]
                rid = rid[:-2] if rid.endswith("/1") else rid
                fh.write(f">{s}|{want.get(rid, '?')}|{rid}\n")
            else:
                fh.write(line + "\n")

with open(f"{V}/tables/extracted_other_species_summary.tsv", "w") as fh:
    fh.write("sample\tspecies\treads_conf0\tstill_classified_conf0.1\n")
    for r in summary:
        fh.write("\t".join(map(str, r)) + "\n")
        print(*r)
