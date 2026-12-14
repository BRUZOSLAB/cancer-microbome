# ------------------------------------------------------------------------------
# 11_synthetic_adapter_dimers.py
# Purpose: Make 1,000 synthetic adapter-dimer read pairs and classify them with
#          the pipeline database, to see where pure adapter dimers land.
# Inputs:  Kraken 2 standard-16.
# Outputs: atlas_validation/synthetic/ (reads, Kraken 2 reports, Bracken).
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/11_synthetic_adapter_dimers.py
# ------------------------------------------------------------------------------
"""1000 synthetic read pairs = random 10-40 bp insert (GC 36%, cockle-like) + TruSeq adapter read-through
(R1: AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC + index + ATCTCGTATGCCGTCTTCTGCTTG; R2: AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT...)
+ poly-G fill to 150 bp. Classified with the pipeline DB to see where pure adapter dimers land."""
import os
import random
random.seed(7)
V=(os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data") + "/atlas_validation/synthetic")
A1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"; P7="ATCTCGTATGCCGTCTTCTGCTTG"
A2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT"
comp=str.maketrans("ACGT","TGCA")
def rnd(n): return "".join(random.choices("ACGT",weights=[32,18,18,32],k=n))
with open(f"{V}/synth_1.fq","w") as f1, open(f"{V}/synth_2.fq","w") as f2:
    for i in range(1000):
        ins=rnd(random.randint(10,40)); idx=rnd(8)
        r1=(ins+A1+idx+P7+"G"*150)[:150]; r2=(ins.translate(comp)[::-1]+A2+"G"*150)[:150]
        for f,r in ((f1,r1),(f2,r2)): f.write(f"@s{i}\n{r}\n+\n{'I'*150}\n")
