# ------------------------------------------------------------------------------
# pileup_counts.py
# Purpose: Parse single-sample `samtools mpileup` (no reference) from stdin
#          into per-position A/C/G/T counts over a fixed region grid. Usage:
#          pileup_counts.py regions.tsv out.npy regions.tsv:
#          chrom<TAB>start(1-based)<TAB>end(inclusive). Output uint16 array
#          (Npos,4).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && python scripts/pileup_counts.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/pileup_counts.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Parse single-sample `samtools mpileup` (no reference) from stdin into per-position
A/C/G/T counts over a fixed region grid. Usage: pileup_counts.py regions.tsv out.npy
regions.tsv: chrom<TAB>start(1-based)<TAB>end(inclusive). Output uint16 array (Npos,4)."""
import sys, re, numpy as np
reg=[l.split()[:3] for l in open(sys.argv[1]) if l.strip()]
off={}; o=0
for c,s,e in reg:
    s=int(s); e=int(e); off[c]=off.get(c,[])+[(s,e,o)]; o+=e-s+1
arr=np.zeros((o,4),dtype=np.uint16)
caret=re.compile(r'\^.'); indel=re.compile(r'[+-](\d+)')
def clean(s):
    if '^' in s: s=caret.sub('',s)
    if '+' in s or '-' in s:
        out=[];i=0
        for m in indel.finditer(s):
            if m.start()<i: continue
            out.append(s[i:m.start()]); i=m.end()+int(m.group(1))
        out.append(s[i:]); s=''.join(out)
    return s
for line in sys.stdin:
    f=line.split('\t',5)
    c=f[0]; p=int(f[1])
    for s,e,oo in off.get(c,()):
        if s<=p<=e: idx=oo+p-s; break
    else: continue
    b=clean(f[4]).upper()
    arr[idx]=(min(b.count('A'),65535),min(b.count('C'),65535),min(b.count('G'),65535),min(b.count('T'),65535))
np.save(sys.argv[2],arr)
