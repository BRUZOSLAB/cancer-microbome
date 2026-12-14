#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# snapshot.sh
# Purpose: Print every number of the progress update in one pass (Markdown), so
#          that no two numbers come from different times.
# Inputs:  results/; manifests/ena_metadata.tsv.
# Outputs: Markdown on stdout.
# Run:     source read-level/config/paths.env && bash read-level/05_early_qc_and_reports/01_batch_confounding/snapshot.sh > snapshot.md
# ------------------------------------------------------------------------------
# Single-pass snapshot: every number in the update deck, one timestamp, so no
# two figures can disagree. Live numbers are recomputed; archive-verified numbers
# (ENA round-trip) are static and labelled as such.
set -uo pipefail
# Paths: from read-level/config/paths.env (source it before running; sbatch
# passes the environment on). The defaults are the original locations.
# slurm-406 sees /mnt/slurm-406/<user> as /scratch/<user>; _here picks the visible one,
# so paths sourced on the login node still work inside jobs on slurm-406.
_here() { local p="$1" q="$1"; [ -e "$p" ] || case "$p" in
  /mnt/slurm-406/*) q="/scratch/${p#/mnt/slurm-406/}" ;; /scratch/*) q="/mnt/slurm-406/${p#/scratch/}" ;; esac
  [ -e "$q" ] && p="$q"; printf '%s' "$p"; }
for _v in COCKLE_ROOT WORK_ROOT READ_LEVEL_DIR RESULTS_DIR ATLAS_DIR ANALYSIS_DIR CAMI_DIR KRAKEN2_DB; do
  if [ -n "${!_v:-}" ]; then export "$_v=$(_here "${!_v}")"; fi
done
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/scratch/ahakimzadeh/Alicia_nature_data}")"
WORK_ROOT="$(_here "${WORK_ROOT:-/mnt/slurm-406/ahakimzadeh}")"
for c in "${COCKLE_ROOT}"; do
    [[ -d "$c/results" ]] && DATA="$c" && break
done
R="$DATA/results"; M="$DATA/manifests/ena_metadata.tsv"
TS=$(date '+%Y-%m-%d %H:%M:%S %Z')
N=563

echo "# Verified snapshot — all counts from one pass"
echo
echo "Generated: **$TS**"
echo "Host: \`$(hostname)\` · Data: \`$DATA\`"
echo
echo "Regenerate with: \`bash ${WORK_ROOT}/microbiome_qc/snapshot.sh\`"
echo
echo "---"
echo
echo "## 1. Pipeline progress (live)"
echo
echo "| Stage | Done | of | % |"
echo "|---|---|---|---|"
for d in 01_trimmed 02_host_removed 03_human_removed 04_dedup 05_kraken2 06_bracken 07_kaiju; do
  n=$(ls -1 $R/$d 2>/dev/null | sed -E 's/\.(fastq|fq)\.gz$//; s/_[12]$//; s/\..*$//' | sort -u | wc -l)
  printf "| %s | %d | %d | %d%% |\n" "$d" "$n" "$N" "$((n*100/N))"
done
echo
KR=$(ls -1 $R/05_kraken2/*.kraken2.report 2>/dev/null | wc -l)
BR=$(ls -1 $R/06_bracken/*.bracken.genus.tsv 2>/dev/null | wc -l)
echo "**Classification files actually complete:** Kraken 2 = **$KR**, Bracken genus = **$BR**"
echo
echo "> Counting rule: a sample counts as done only when its \`.kraken2.report\` /"
echo "> \`.bracken.genus.tsv\` exists. The stage table above counts any file bearing"
echo "> the sample name, so it can lead by one or two while a task is mid-write."
echo
echo "---"
echo
echo "## 2. Bacterial fraction (live, n=$KR)"
echo
for f in $R/05_kraken2/*.kraken2.report; do
  [[ -e "$f" ]] || continue
  awk -F'\t' -v s="$(basename "$f" .kraken2.report)" '
    $5==0{u=$2} $5==1{r=$2} $5==2&&$4=="D"{b=$2}
    END{t=u+r; if(t>0) printf "%s\t%d\t%d\t%d\t%.6f\t%.2f\n", s,t,b,u,100*b/t,(0.000101*u>0?b/(0.000101*u):0)}' "$f"
done | sort > /tmp/_snap.tsv
python3 - <<'PY'
import json,glob,os
lib={}
for p in glob.glob(os.environ.get("TRIM","")+"/*.fastp.json"):
    try:
        lib[os.path.basename(p)[:-len(".fastp.json")]]=json.load(open(p))["summary"]["after_filtering"]["total_reads"]
    except Exception: pass
rows=[]
for line in open("/tmp/_snap.tsv"):
    s,t,b,u,pn,ratio=line.rstrip("\n").split("\t")
    t,b=int(t),int(b)
    if s in lib and lib[s]>0:
        rows.append((100*b/lib[s], float(pn), float(ratio), t, lib[s]))
rows.sort()
def q(v,p): return v[int(len(v)*p)]
tot=[r[0] for r in rows]; nh=sorted(r[1] for r in rows); fl=sorted(r[2] for r in rows)
print("| Denominator | Median | Q1 | Q3 | n |")
print("|---|---|---|---|---|")
print("| %% of **everything sequenced** | **%.4f%%** | %.4f%% | %.4f%% | %d |"%(q(tot,.5),q(tot,.25),q(tot,.75),len(rows)))
print("| %% of **non-host reads** | **%.4f%%** | %.4f%% | %.4f%% | %d |"%(q(nh,.5),q(nh,.25),q(nh,.75),len(rows)))
print()
print("1 bacterial read in **%d** of everything sequenced; 1 in **%d** of non-host reads."%(round(100/q(tot,.5)),round(100/q(nh,.5))))
print()
print("## 3. Signal above the false-positive floor (live)")
print()
print("| Metric | Value |")
print("|---|---|")
print("| Samples tested | **%d** |"%len(fl))
print("| Below the floor (ratio < 1) | **%d** |"%sum(1 for x in fl if x<1))
print("| Median margin | **%.2f×** |"%q(fl,.5))
print("| Q1 / Q3 | %.2f× / %.2f× |"%(q(fl,.25),q(fl,.75)))
print("| Above 10× | **%d** |"%sum(1 for x in fl if x>10))
print("| Minimum | %.2f× |"%fl[0])
PY
echo
echo "> Distinct from the repo's **5.2×**, which is a single pooled calibration on"
echo "> 2,000,000 fragments from one pilot run (\`docs/methods.md:128\`). The figure"
echo "> above is the median per-sample margin. Different quantities, both correct."
echo
echo "---"
echo
echo "## 4. Top genera (live, excluding *Homo*)"
echo
NG=$(ls $R/06_bracken/*.bracken.genus.tsv 2>/dev/null)
if [[ -n "$NG" ]]; then
awk -F'\t' 'FNR==1{n++;next}{g[$1]+=$6} $6>0{p[$1]++} END{
  printf "| Genus | Reads | Present in |\n|---|---|---|\n"
  for(k in g) if(k!="Homo") printf "| *%s* | %d | %d / %d |\n", k, g[k], p[k], n
}' $NG | { read -r h1; read -r h2; echo "$h1"; echo "$h2"; sort -t'|' -k3,3 -rn; } | head -12
echo
echo "**Homo:** $(awk -F'\t' 'FNR==1{next} $1=="Homo"{s+=$6; c++} END{printf "%d reads in %d samples", s, c}' $NG)"
echo
echo "> *Homo* is a mixture, not pure human. standard-16 holds human as its only"
echo "> eukaryote, so cockle sequence has nowhere correct to land; pure cockle alone"
echo "> produced 0.33% *Homo* calls in calibration."
fi
echo
echo "### Gemykrogvirus (reagent contaminant)"
echo
awk -F'\t' -v MM="$M" '
 BEGIN{ while((getline l < MM)>0){ split(l,a,"\t"); prep[a[1]]=a[7] } 
        print "| Sample | Reads | Prep |"; print "|---|---|---|" }
 FNR==1{ s=FILENAME; sub(/.*\//,"",s); sub(/\.bracken\.genus\.tsv$/,"",s); next }
 $1=="Gemykrogvirus" && $6>0 { printf "| %s | %d | %s |\n", s, $6, (prep[s]?prep[s]:"NA"); t+=$6; if(prep[s]=="wga") w+=$6 }
 END{ printf "| **TOTAL** | **%d** | **%.3f%% in WGA** |\n", t, 100*w/t }' $NG
echo
echo "---"
echo
echo "## 5. Unmapped reads in submitted BAMs — note the units"
echo
if [[ -f /tmp/idx75.tsv ]]; then
echo "\`idxstats\` distinguishes **two** pools. Only the first is what microbes live in."
echo
echo "| Pool | Meaning | Median | Min count | Max count |"
echo "|---|---|---|---|---|"
sort -t$'\t' -k6,6g /tmp/idx75.tsv | awk -F'\t' '{v[NR]=$6; c[NR]=$5}
  END{ mn=c[1]; mx=c[1]; for(i=1;i<=NR;i++){if(c[i]<mn)mn=c[i]; if(c[i]>mx)mx=c[i]}
       printf "| **Both mates unmapped** (`*`) | where microbial pairs are | **%.2f%%** | **%d** | %d |\n", v[int(NR*0.5)], mn, mx }'
sort -t$'\t' -k7,7g /tmp/idx75.tsv | awk -F'\t' '{v[NR]=$7; c[NR]=$4}
  END{ mn=c[1]; mx=c[1]; for(i=1;i<=NR;i++){if(c[i]<mn)mn=c[i]; if(c[i]>mx)mx=c[i]}
       printf "| Singletons (one mate mapped) | host debris, excluded | %.2f%% | %d | %d |\n", v[int(NR*0.5)], mn, mx }'
sort -t$'\t' -k8,8g /tmp/idx75.tsv | awk -F'\t' '{v[NR]=$8; c[NR]=$4+$5}
  END{ mn=c[1]; mx=c[1]; for(i=1;i<=NR;i++){if(c[i]<mn)mn=c[i]; if(c[i]>mx)mx=c[i]}
       printf "| Both combined | all unmapped-flagged | %.2f%% | %d | %d |\n", v[int(NR*0.5)], mn, mx }'
echo
awk -F'\t' 'BEGIN{z=0} $5==0{z++} END{printf "BAMs inspected: **%d distinct**. With **zero** both-unmapped reads: **%d**.\n", NR, z}' /tmp/idx75.tsv
echo
echo "> **Use the first row for the deck.** The \"2.3 million reads / 1.2% typical\""
echo "> figures are the both-mates-unmapped pool. Quoting a count from one row and a"
echo "> percentage from another is the error to avoid — the combined pool is roughly"
echo "> double, because singletons are about as numerous as genuine unmapped pairs."
fi
echo
echo "---"
echo
echo "## 6. ENA round-trip proof (archive-verified, static)"
echo
echo "Run **ERR10694381**, from \`samtools flagstat\` on the complete submitted BAM"
echo "and the ENA-distributed FASTQ. Re-verified by independent name intersection."
echo
echo "| Quantity | Value |"
echo "|---|---|"
echo "| Rows in BAM | 35,201,401 |"
echo "| **Reads (primary records)** | **34,202,764** |"
echo "| Supplementary rows (no sequence) | 998,637 |"
echo "| Secondary rows | 0 |"
echo "| QC-failed | 0 |"
echo "| Duplicates (marked, retained) | 3,260,642 |"
echo "| Singletons | 251,551 |"
echo "| **Reads in ENA FASTQ** | **34,202,764** |"
echo "| Read-pairs both mates unmapped | 259,936 |"
echo "| **Of those, found in ENA FASTQ** | **259,936** |"
echo "| **Missing** | **0** |"
echo
echo "> Verified independently: \`sort -u\` on both name sets, then \`comm\`."
echo "> Match on the *original instrument* read names; ENA's renamed"
echo "> \`ERR10694381.N\` identifiers give a spurious zero overlap."
echo
echo "---"
echo
echo "## 7. Cohort and pairs (live)"
echo
echo "| Status | Cohort | Classified | Pending |"
echo "|---|---|---|---|"
awk -F'\t' 'NR>1{print $1"\t"$3}' "$M" | sort > /tmp/_all.tsv
for st in healthy tumor "matched host" "unmatched host"; do
  tot=$(awk -F'\t' -v S="$st" '$2==S' /tmp/_all.tsv | wc -l)
  cls=$(awk -F'\t' -v S="$st" '$2==S{print $1}' /tmp/_all.tsv | while read s; do [[ -f "$R/05_kraken2/$s.kraken2.report" ]] && echo 1; done | wc -l)
  printf "| %s | %d | %d | %d |\n" "$st" "$tot" "$cls" "$((tot-cls))"
done
echo
echo "> Pending samples are **queued, not excluded**. The only rule is whether a"
echo "> Kraken 2 report exists yet."
echo
awk -F'\t' 'NR>1 && ($3=="tumor"||$3=="matched host"){
   k=$8; if($3=="tumor"){tp[k]=$7;ts[k]=$1} else {hp[k]=$7;hs[k]=$1;ht[k]=$10} }
 END{ for(k in tp) if(k in hp){
     t=(tp[k]=="native"&&hp[k]=="native")?((ht[k]=="foot")?1:2):((tp[k]=="wga"&&hp[k]=="wga")?3:4)
     printf "%d\t%s\t%s\n", t, ts[k], hs[k] } }' "$M" | sort -n > /tmp/_pairs.tsv
echo "| Pair tier | Total | Complete now |"
echo "|---|---|---|"
for t in 1 2 3 4; do
  tot=$(awk -F'\t' -v T=$t '$1==T' /tmp/_pairs.tsv | wc -l)
  c=$(awk -F'\t' -v T=$t '$1==T{print $2"\t"$3}' /tmp/_pairs.tsv | while IFS=$'\t' read a b; do
        [[ -f "$R/05_kraken2/$a.kraken2.report" && -f "$R/05_kraken2/$b.kraken2.report" ]] && echo 1; done | wc -l)
  printf "| %d | %d | %d |\n" "$t" "$tot" "$c"
done
T12=$(awk -F'\t' '$1<=2' /tmp/_pairs.tsv | wc -l)
C12=$(awk -F'\t' '$1<=2{print $2"\t"$3}' /tmp/_pairs.tsv | while IFS=$'\t' read a b; do
        [[ -f "$R/05_kraken2/$a.kraken2.report" && -f "$R/05_kraken2/$b.kraken2.report" ]] && echo 1; done | wc -l)
GEN=$(awk -F'\t' 'FNR==1{n++;next} $6>0{g[$1]++} END{for(k in g) if(g[k]>=0.5*n) c++; print c+0}' $NG)
echo
awk -v c=$C12 -v t=$T12 -v g=$GEN 'BEGIN{
  printf "**Main analysis set (tiers 1-2): %d of %d pairs complete.**\n\n", c, t
  printf "| | Value |\n|---|---|\n"
  printf "| Genera passing 50%% prevalence | %d |\n", g
  printf "| Bonferroni threshold | %.3g |\n", 0.05/g
  printf "| Permutation floor at n=%d | %.4g |\n", c, 2/(2^c)
  printf "| Permutation floor at n=%d | %.4g |\n", t, 2/(2^t)
  printf "| Minimum pairs for significance | 12 |\n"
}'
rm -f /tmp/_snap.tsv /tmp/_all.tsv /tmp/_pairs.tsv
