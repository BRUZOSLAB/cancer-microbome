#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# qc_report.sh
# Purpose: Cohort QC from the pipeline results so far: BAM-to-FASTQ read loss,
#          microbial signal against the false-positive floor, and the number of
#          tumor/host pairs available for the paired test.
# Inputs:  results/ (01_trimmed onward); manifests/ena_metadata.tsv,
#          skipped_bam_only.tsv.
# Outputs: $WORK_ROOT/microbiome_qc/runs/<timestamp>/ (00_summary.txt and
#          per-check tables).
# Run:     source read-level/config/paths.env && sbatch read-level/05_early_qc_and_reports/01_batch_confounding/qc_report.sh
# Note:    #SBATCH --output/--error below are the original locations; override them on the sbatch command line.
# ------------------------------------------------------------------------------
# =============================================================================
# qc_report.sh - cohort QC and statistical-viability report for the cockle
#                incidental-microbiome study (ENA PRJEB58149).
#
# Answers three questions, from whatever the pipeline has finished so far:
#   1. Did the ENA BAM->FASTQ regeneration lose microbial reads?
#   2. Is the recovered microbial signal above the method's false-positive floor?
#   3. Are there enough tumour/host PAIRS for the paired test to be able to work?
#
# Safe to run at any time, including while the pipeline is still going. It only
# READS from results/ and manifests/, and writes to its own timestamped folder.
#
# USE:  sbatch qc_report.sh          (or: bash qc_report.sh)
# =============================================================================
#SBATCH --job-name=cockle_qc
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/ahakimzadeh/microbiome_qc/logs/qc_%j.out
#SBATCH --error=/scratch/ahakimzadeh/microbiome_qc/logs/qc_%j.out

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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"

# The data sits on slurm-406's local disk. That node calls it /scratch; every
# other host reaches the same bytes over NFS as /mnt/slurm-406. Resolve whichever
# exists so this runs from the login node or from any compute node.
for cand in "${COCKLE_ROOT}"; do
    [[ -d "$cand/results" ]] && DATA="$cand" && break
done
if [[ -z "${DATA:-}" ]]; then
    echo "ERROR: cannot find the data root from $(hostname)." >&2
    echo "  ${COCKLE_ROOT} has no results/." >&2
    exit 1
fi

BASE="${WORK_ROOT}/microbiome_qc"
OUT="$BASE/runs/$(date +%Y%m%d_%H%M%S)"
mkdir -p "$OUT" "$BASE/logs"

R="$DATA/results"
M="$DATA/manifests/ena_metadata.tsv"
SUM="$OUT/00_summary.txt"

# Calibrated on 2,000,000 pure-cockle fragments: the bacterial call rate when
# every such call is false by construction. See nextflow.config.
FLOOR_RATE=0.000101

exec > >(tee -a "$SUM") 2>&1
echo "==============================================================="
echo " Cockle incidental-microbiome - QC and viability report"
echo " generated : $(date '+%Y-%m-%d %H:%M:%S %Z')"
echo " host      : $(hostname)"
echo " data root : $DATA"
echo " output    : $OUT"
echo "==============================================================="
echo

# --- 1. per-sample bacterial yield ------------------------------------------
echo "[1/7] reading Kraken2 reports ..."
for f in "$R"/05_kraken2/*.kraken2.report; do
    [[ -e "$f" ]] || continue
    awk -F'\t' -v s="$(basename "$f" .kraken2.report)" -v fr="$FLOOR_RATE" '
        $5==0            {unc=$2}
        $5==1            {root=$2}
        $5==2   && $4=="D"{bact=$2}
        $5==2759&& $4=="D"{euk=$2}
        END{
            tot=unc+root
            if(tot>0){
                floor = fr*unc
                printf "%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.2f\n", \
                    s, tot, bact, unc, 100*bact/tot, 100*euk/tot, (floor>0? bact/floor : 0)
            }
        }' "$f"
done | sort > "$OUT/kraken_raw.tsv"
NK=$(wc -l < "$OUT/kraken_raw.tsv")
echo "      $NK samples classified"

# --- 2. library size from fastp ----------------------------------------------
echo "[2/7] reading fastp summaries ..."
python3 - "$R/01_trimmed" "$OUT/libsize.tsv" <<'PY'
import json, os, sys, glob
d, out = sys.argv[1], sys.argv[2]
with open(out, "w") as fh:
    for p in sorted(glob.glob(os.path.join(d, "*.fastp.json"))):
        s = os.path.basename(p)[:-len(".fastp.json")]
        try:
            with open(p) as f:
                j = json.load(f)
            fh.write("%s\t%d\n" % (s, j["summary"]["after_filtering"]["total_reads"]))
        except Exception:
            pass
PY
echo "      $(wc -l < "$OUT/libsize.tsv") fastp summaries"

# --- 3. route labels ----------------------------------------------------------
tail -n +2 "$DATA/manifests/skipped_bam_only.tsv" 2>/dev/null | awk -F'\t' '{print $2}' | sort -u > "$OUT/bam_codes.txt"
awk -F'\t' 'NR>1{print $1"\t"$3"\t"$7"\t"$8"\t"$10}' "$M" | sort > "$OUT/meta.tsv"

# master per-sample table
join -t$'\t' "$OUT/kraken_raw.tsv" "$OUT/libsize.tsv" 2>/dev/null \
 | awk -F'\t' -v BAM="$OUT/bam_codes.txt" -v MET="$OUT/meta.tsv" '
   BEGIN{
     while((getline l < BAM)>0) bam[l]=1
     while((getline l < MET)>0){ split(l,a,"\t"); dis[a[1]]=a[2]; prep[a[1]]=a[3]; ind[a[1]]=a[4]; tis[a[1]]=a[5] }
     print "sample\troute\tdisease\tprep\ttissue\tlibrary_reads\tnonhost_reads\tbacterial_reads\tpct_of_library\tpct_of_nonhost\tsignal_over_floor"
   }
   {
     route = ($1 in bam) ? "BAM_direct" : "ENA_fastq"
     lib=$8; nh=$2; b=$3
     printf "%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%.6f\t%.6f\t%.2f\n", \
       $1, route, (dis[$1]?dis[$1]:"NA"), (prep[$1]?prep[$1]:"NA"), (tis[$1]?tis[$1]:"NA"), \
       lib, nh, b, (lib>0?100*b/lib:0), $5, $7
   }' > "$OUT/02_per_sample.tsv"
echo "      wrote 02_per_sample.tsv ($(( $(wc -l < "$OUT/02_per_sample.tsv") - 1 )) samples)"
echo

# --- 4. route comparison ------------------------------------------------------
echo "--- Q1. Did ENA's BAM->FASTQ conversion lose microbial reads? ---"
{
  echo -e "route\tn\tmedian_pct_of_nonhost\tQ1\tQ3\tmedian_pct_of_library\tmedian_nonhost_pct"
  for rt in BAM_direct ENA_fastq; do
    awk -F'\t' -v R="$rt" 'NR>1 && $2==R {print $10"\t"$9"\t"($6>0?100*$7/$6:0)}' "$OUT/02_per_sample.tsv" \
    | sort -g | awk -v R="$rt" '{a[NR]=$1;b[NR]=$2;c[NR]=$3}
       END{ if(NR>0) printf "%s\t%d\t%.4f\t%.4f\t%.4f\t%.5f\t%.3f\n", R, NR, a[int(NR*0.5)], a[int(NR*0.25)], a[int(NR*0.75)], b[int(NR*0.5)], c[int(NR*0.5)] }'
  done
} | tee "$OUT/03_route_comparison.tsv" | column -t -s$'\t'
echo
echo "  Read the FIRST numeric column. Both routes ultimately derive from the same"
echo "  submitted BAMs, so this tests ENA's regeneration step, not the original lab"
echo "  pipeline. Evidence for that is section Q1b below."
echo

# --- 4b. unmapped reads retained in submitted BAMs ----------------------------
echo "--- Q1b. Do the SUBMITTED BAMs still contain unmapped reads? ---"
{
  for f in "$DATA"/fastq_from_bam/*.idxstats "$DATA"/alicia_bundle/golden_set/unmapped/*.idxstats; do
      [[ -e "$f" ]] || continue
      awk -F'\t' -v n="$(basename "$f" .idxstats)" '
        $1=="*"{un=$4} $1!="*"{m+=$3}
        END{ if(m+un>0) printf "%s\t%.4f\t%d\t%d\n", n, 100*un/(m+un), un, m+un }' "$f"
  done
} | sort -u -k1,1 > "$OUT/07_unmapped_bams.tsv"
sort -t$'\t' -k2,2g "$OUT/07_unmapped_bams.tsv" | awk -F'\t' '
  {v[NR]=$2; u[NR]=$3; if($3==0) z++}
  END{
    if(NR==0){ print "  no idxstats files found"; exit }
    printf "  distinct submitted BAMs inspected : %d\n", NR
    printf "  BAMs with ZERO unmapped reads     : %d\n", z+0
    printf "  smallest unmapped count           : %d reads (%.2f%%)\n", u[1], v[1]
    printf "  median unmapped                   : %.2f%%\n", v[int(NR*0.5)]
    printf "  largest unmapped                  : %d reads (%.2f%%)\n", u[NR], v[NR]
  }'
echo

# --- 5. noise floor -----------------------------------------------------------
echo "--- Q2. Is the signal above the false-positive floor? ---"
awk -F'\t' 'NR>1{print $11}' "$OUT/02_per_sample.tsv" | sort -g | awk '
  {v[NR]=$1; if($1<1) below++; if($1>10) above10++}
  END{
    if(NR==0) exit
    printf "  samples                    : %d\n", NR
    printf "  BELOW the floor (ratio<1)  : %d\n", below+0
    printf "  above 10x floor            : %d\n", above10+0
    printf "  min / median / Q3          : %.2fx / %.2fx / %.2fx\n", v[1], v[int(NR*0.5)], v[int(NR*0.75)]
  }'
echo

# --- 6. pairs and statistical viability ---------------------------------------
echo "--- Q3. Are there enough tumour/host PAIRS? ---"
awk -F'\t' 'NR>1 && ($3=="tumor"||$3=="matched host"){
     k=$8
     if($3=="tumor"){ tp[k]=$7; ts[k]=$1 } else { hp[k]=$7; hs[k]=$1; ht[k]=$10 }
   }
   END{
     for(k in tp) if(k in hp){
       tier = (tp[k]=="native"&&hp[k]=="native") ? ((ht[k]=="foot")?1:2) \
            : ((tp[k]=="wga"&&hp[k]=="wga") ? 3 : 4)
       printf "%d\t%s\t%s\t%s\t%s\n", tier, k, ts[k], hs[k], ht[k]
     }
   }' "$M" | sort -n > "$OUT/pairs_body.tmp"
{ printf 'tier\tindividual\ttumour_sample\thost_sample\thost_tissue\n'
  cat "$OUT/pairs_body.tmp"; } > "$OUT/04_pairs.tsv"
rm -f "$OUT/pairs_body.tmp"

# which pairs are actually usable right now
{
  echo -e "tier\ttotal_pairs\tcomplete_now"
  for t in 1 2 3 4; do
    tot=$(awk -F'\t' -v T=$t 'NR>1 && $1==T' "$OUT/04_pairs.tsv" | wc -l)
    cmp=$(awk -F'\t' -v T=$t 'NR>1 && $1==T{print $3"\t"$4}' "$OUT/04_pairs.tsv" \
          | while IFS=$'\t' read -r a b; do
              [[ -f "$R/05_kraken2/$a.kraken2.report" && -f "$R/05_kraken2/$b.kraken2.report" ]] && echo 1
            done | wc -l)
    echo -e "$t\t$tot\t$cmp"
  done
} > "$OUT/05_pair_status.tsv"
column -t -s$'\t' "$OUT/05_pair_status.tsv" | sed 's/^/  /'

T12=$(awk -F'\t'  'NR>1 && $1<=2{s+=$2} END{print s+0}' "$OUT/05_pair_status.tsv")
C12=$(awk -F'\t'  'NR>1 && $1<=2{s+=$3} END{print s+0}' "$OUT/05_pair_status.tsv")
echo
echo "  tier 1-2 (the default analysis set): $C12 of $T12 pairs complete"

# genera surviving the prevalence filter set the multiple-testing burden
NG=$(ls "$R"/06_bracken/*.bracken.genus.tsv 2>/dev/null)
if [[ -n "$NG" ]]; then
  GEN=$(awk -F'\t' 'FNR==1{n++;next} $6>0{g[$1]++} END{for(k in g) if(g[k]>=0.5*n) c++; print c+0}' $NG)
else
  GEN=0
fi

awk -v n_now="$C12" -v n_max="$T12" -v ntest="$GEN" 'BEGIN{
  printf "  genera passing 50%% prevalence      : %d  (multiple-testing burden)\n", ntest
  if(ntest>0){
    alpha=0.05/ntest
    printf "  Bonferroni threshold               : %.3g\n", alpha
  }
  printf "\n  Exact permutation test: the smallest p-value ANY taxon can reach is\n"
  printf "  2/2^n, reached only when every pair moves the same direction.\n\n"
  printf "    n = %-3d (complete now)  floor = %.4g   %s\n", n_now, (n_now>0?2/(2^n_now):1), \
    (ntest>0 && n_now>0 && 2/(2^n_now) < 0.05/ntest ? "significance POSSIBLE" : "CANNOT reach significance")
  printf "    n = %-3d (when finished) floor = %.4g   %s\n", n_max, (n_max>0?2/(2^n_max):1), \
    (ntest>0 && n_max>0 && 2/(2^n_max) < 0.05/ntest ? "significance POSSIBLE" : "CANNOT reach significance")
  if(ntest>0){
    a=0.05/ntest
    for(n=2;n<=40;n++) if(2/(2^n) < a){ printf "\n  minimum pairs needed for significance to be possible: n = %d\n", n; break }
  }
}'
echo

# --- 7. unpaired option and depth ---------------------------------------------
echo "--- Unpaired alternative (more power, needs covariate control) ---"
awk -F'\t' 'NR>1{c[$3]++} END{for(k in c) printf "  %-15s %d classified\n", k, c[k]}' "$OUT/02_per_sample.tsv" | sort -k2 -rn
echo
echo "--- Bacterial read depth in tier 1-2 paired samples ---"
awk -F'\t' 'NR>1 && $1<=2{print $3"\n"$4}' "$OUT/04_pairs.tsv" | sort -u > "$OUT/paired_samples.txt"
awk -F'\t' -v P="$OUT/paired_samples.txt" '
  BEGIN{ while((getline l < P)>0) want[l]=1 }
  NR>1 && ($1 in want){ print $8 }' "$OUT/02_per_sample.tsv" | sort -n | awk '
  {v[NR]=$1}
  END{
    if(NR==0){ print "  none classified yet"; exit }
    printf "  n=%d   min %d   Q1 %d   median %d   Q3 %d   max %d\n", NR, v[1], v[int(NR*0.25)], v[int(NR*0.5)], v[int(NR*0.75)], v[NR]
    printf "  samples under 1000 bacterial reads: "
    c=0; for(i=1;i<=NR;i++) if(v[i]<1000) c++
    print c
  }'
echo

# --- 8. top genera ------------------------------------------------------------
if [[ -n "$NG" ]]; then
  awk -F'\t' 'FNR==1{n++;next} {g[$1]+=$6} $6>0{p[$1]++}
     END{ for(k in g) printf "%s\t%d\t%d\t%d\n", k, g[k], p[k], n }' $NG \
   | sort -t$'\t' -k2,2rn > "$OUT/genera_body.tmp"
  { printf 'genus\ttotal_reads\tsamples_present\tfiles_scanned\n'
    cat "$OUT/genera_body.tmp"; } > "$OUT/06_top_genera.tsv"
  rm -f "$OUT/genera_body.tmp"
  echo "--- Top genera by TOTAL READS (excluding Homo) ---"
  echo "  Prevalence alone is misleading: many genera appear in nearly every"
  echo "  sample at trace level. Abundance is the informative ranking."
  awk -F'\t' 'NR>1 && $1!="Homo"' "$OUT/06_top_genera.tsv" | head -10 \
   | awk -F'\t' '{printf "  %-24s %12d reads   in %3d / %d samples\n", $1, $2, $3, $4}'
fi
echo
echo "==============================================================="
echo " Files written to: $OUT"
ls -1 "$OUT" | sed 's/^/   /'
echo "==============================================================="
