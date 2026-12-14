#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# 02_strain.py
# Purpose: I_batch_strain step 2: which genome, and which strain, do the
#          Brevundimonas/Agrobacterium reads come from?
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/I_batch_strain" && python scripts/02_strain.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/I_batch_strain/scripts/02_strain.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""I_batch_strain step 2: which genome, and which strain, do the Brevundimonas/Agrobacterium reads come from?

A. Per read: aligned length >= 80 bp and identity >= 0.90 (1 - NM / alignment columns), MAPQ >= 10.
   Per sample, counts per genome; per read identity.
B. Dominant Brevundimonas and Agrobacterium genome = the most reads summed over batch-lane samples.
C. Strain test on each dominant genome (samtools mpileup, MAPQ >= 10, baseQ >= 20):
   - lane consensus: bases pooled over that lane's batch samples, position kept if depth >= 3 and
     major base >= 80%. For a sample's own lane the consensus leaves that sample out.
   - per sample x lane: mismatch rate of the sample's read bases against that lane's consensus.
     Same strain -> about the sequencing error rate; another strain -> higher.
   - lane vs lane: differences between lane consensuses at positions defined in both.
Usage: 02_strain.py <workdir>
"""
import collections, gzip, os, re, subprocess, sys
import numpy as np
import pandas as pd

W = sys.argv[1]
OUT = os.path.join(W, "results"); os.makedirs(OUT, exist_ok=True)
S = pd.read_csv(f"{W}/ref/samples.tsv", sep="\t")
G = pd.read_csv(f"{W}/ref/genomes.tsv", sep="\t").set_index("acc")
LANES = sorted(S.loc[S.group == "batch", "lane"].unique())
cig = re.compile(r"(\d+)([MIDNSHP=X])")


def reads(sample):
    p = subprocess.Popen(["samtools", "view", "-q", "10", f"{W}/out/{sample}.bam"], stdout=subprocess.PIPE, text=True)
    for line in p.stdout:
        f = line.split("\t", 12)
        m = i = d = 0
        for n, op in cig.findall(f[5]):
            n = int(n)
            if op in "M=X": m += n
            elif op == "I": i += n
            elif op == "D": d += n
        if m + i < 80: continue
        nm = re.search(r"\tNM:i:(\d+)", line)
        if not nm: continue
        ident = 1 - int(nm.group(1)) / (m + i + d)
        if ident < 0.90: continue
        yield f[2].split("|")[0], ident


rows = []
for s in S.sample_code:
    c = collections.defaultdict(list)
    for g, ident in reads(s):
        c[g].append(ident)
    for g, v in c.items():
        rows.append((s, g, len(v), float(np.median(v)), float(np.mean(np.array(v) >= 0.99))))
H = pd.DataFrame(rows, columns=["sample_code", "genome", "reads", "median_identity", "frac_id_ge_0.99"])
H = H.join(G[["genus", "species"]], on="genome").merge(S[["sample_code", "group", "lane", "country_name", "tissue_name"]], on="sample_code")
H.to_csv(f"{OUT}/hits_per_sample_genome.tsv", sep="\t", index=False)
H["genus0"] = H.genus.str.replace(r"_[A-Z]+$", "", regex=True)

summary = []
dominant = {}
for gen in ["Brevundimonas", "Agrobacterium"]:
    h = H[H.genus0 == gen]
    tot = h[h.group == "batch"].groupby("genome").reads.sum().sort_values(ascending=False)
    dominant[gen] = tot.index[0]
    print(f"\n== {gen}: top genomes over batch samples\n" + tot.head(5).to_frame().join(G.species).to_string())
    for s, d in h.groupby("sample_code"):
        top = d.sort_values("reads", ascending=False).iloc[0]
        dom = d[d.genome == dominant[gen]]
        summary.append(dict(sample_code=s, genus=gen, genus_reads=int(d.reads.sum()),
                            top_genome=top.genome, top_species=top.species, top_share=top.reads / d.reads.sum(),
                            dominant_genome_share=(dom.reads.sum() / d.reads.sum()) if len(dom) else 0.0,
                            dominant_median_identity=float(dom.median_identity.iloc[0]) if len(dom) else np.nan,
                            dominant_frac_id_ge_0_99=float(dom["frac_id_ge_0.99"].iloc[0]) if len(dom) else np.nan))
M = pd.DataFrame(summary).merge(S, on="sample_code")
M.to_csv(f"{OUT}/genus_summary_per_sample.tsv", sep="\t", index=False)

# ---- C. strain test
BASES = "ACGT"


def pileup_counts(genome):
    contigs = [l.split("\t")[0] for l in open(f"{W}/ref/panel.fa.fai") if l.startswith(genome + "|")]
    bed = f"{OUT}/{genome}.bed"
    with open(bed, "w") as fh:
        for l in open(f"{W}/ref/panel.fa.fai"):
            f = l.split("\t")
            if f[0] in set(contigs): fh.write(f"{f[0]}\t0\t{f[1]}\n")
    bams = [f"{W}/out/{s}.bam" for s in S.sample_code]
    cmd = ["samtools", "mpileup", "-B", "-q", "10", "-Q", "20", "-l", bed, "-f", f"{W}/ref/panel.fa", "--no-output-ends", "--no-output-ins", "--no-output-del", *bams]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    n = len(bams)
    pos, cnt = [], []
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        ref = f[2].upper()
        row = np.zeros((n, 4), dtype=np.int32)
        for k in range(n):
            b = f[4 + 3 * k]
            if b in ("", "*"): continue
            b = b.replace(".", ref).replace(",", ref).upper()
            for j, x in enumerate(BASES):
                row[k, j] = b.count(x)
        if row.sum() == 0: continue
        pos.append(f[0] + ":" + f[1]); cnt.append(row)
    return pos, np.stack(cnt) if cnt else np.zeros((0, n, 4), dtype=np.int32)


def consensus(c):  # c: positions x 4
    d = c.sum(1); mx = c.max(1); am = c.argmax(1)
    ok = (d >= 3) & (mx >= 0.8 * np.maximum(d, 1))
    return np.where(ok, am, -1)


names = list(S.sample_code); idx = {s: i for i, s in enumerate(names)}
lane_of = dict(zip(S.sample_code, S.lane)); grp = dict(zip(S.sample_code, S.group))
strain_rows, lane_rows = [], []
for gen, genome in dominant.items():
    pos, C = pileup_counts(genome)
    print(f"\n== {gen} {genome}: {len(pos)} covered positions")
    lane_sum = {L: C[:, [idx[s] for s in names if grp[s] == "batch" and lane_of[s] == L], :].sum(1) for L in LANES}
    lane_cons = {L: consensus(v) for L, v in lane_sum.items()}
    for s in names:
        own = C[:, idx[s], :]
        for L in LANES:
            pooled = lane_sum[L] - (own if (grp[s] == "batch" and lane_of[s] == L) else 0)
            cons = consensus(pooled)
            m = cons >= 0
            tot = own[m].sum()
            match = own[m][np.arange(m.sum()), cons[m]].sum() if m.any() else 0
            strain_rows.append(dict(genus=gen, genome=genome, sample_code=s, group=grp[s], sample_lane=lane_of[s], consensus_lane=L,
                                    own_lane=(grp[s] == "batch" and lane_of[s] == L), bases_compared=int(tot),
                                    mismatch_rate=(1 - match / tot) if tot else np.nan))
    for i, A in enumerate(LANES):
        for B in LANES[i + 1:]:
            a, b = lane_cons[A], lane_cons[B]; m = (a >= 0) & (b >= 0)
            lane_rows.append(dict(genus=gen, genome=genome, lane_a=A, lane_b=B, positions=int(m.sum()),
                                  differences=int((a[m] != b[m]).sum()), diff_per_100kb=(a[m] != b[m]).sum() / max(m.sum(), 1) * 1e5))
R = pd.DataFrame(strain_rows); R.to_csv(f"{OUT}/strain_mismatch.tsv", sep="\t", index=False)
L2 = pd.DataFrame(lane_rows); L2.to_csv(f"{OUT}/lane_consensus_distance.tsv", sep="\t", index=False)

pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
print("\n== genus summary\n" + M[["sample_code", "group", "lane", "country_name", "tissue_name", "genus", "genus_reads", "top_species", "top_share", "dominant_genome_share", "dominant_median_identity", "dominant_frac_id_ge_0_99"]].round(4).to_string())
R2 = R[R.bases_compared >= 200]
print("\n== strain: mismatch vs each lane consensus (rows with >= 200 bases)\n" + R2.pivot_table(index=["genus", "group", "sample_lane", "sample_code"], columns="consensus_lane", values="mismatch_rate").round(5).to_string())
print("\n== lane vs lane consensus\n" + L2.round(2).to_string())
print("DONE")
