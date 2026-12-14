#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 03_readcheck.sbatch
# Purpose: Per sample: are the reads Kraken 2 calls Renibacterium, Leclercia or
#          Arcobacteraceae (controls Vibrio, Endozoicomonas) really that taxon?
#          Competitive mapping, identity, coverage evenness, host check and
#          BLAST.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/02_verification_v2/scripts/03_readcheck.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v2/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 03_readcheck.sbatch — are the reads Kraken2 calls <target> really <target>?
# -----------------------------------------------------------------------------
# One array task per sample in readcheck.tsv (targets: Renibacterium,
# Leclercia, Arcobacteraceae; positive controls Vibrio, Endozoicomonas).
#   1. Kraken2 standard-16, confidence 0.05, pipeline flags, on the refined reads,
#      now with per-read output. The report must equal results/05_kraken2.
#   2. For each target of this sample: the reads assigned inside its clade
#      (up to 20,000 pairs, seeded sample).
#   3. Competitive mapping (minimap2 -x sr, best hit only) against the panel of
#      target + neighbour genomes -> which genome, what identity, where.
#   4. Relaxed host screen (cov >= 0.50, div <= 0.15) against host_v2: are they
#      divergent cockle reads?
#   5. Megablast of 50 mate-1 reads against local nt (best hit taxon).
# Output: verification_v2/readcheck/<target>/<sample>.*
# =============================================================================
#SBATCH --job-name=readcheck
#SBATCH --partition=slurm
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=10:00:00
#SBATCH --output=/scratch/ahakimzadeh/readcheck_%A_%a.out
set -euo pipefail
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
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
# A_ROOT: the data root. Default = the archive on slurm-406; on another node it is
# a staged mirror with the same layout (stage_readcheck.sh), harvested back to 406.
A=${A_ROOT:-${COCKLE_ROOT}}
V=$A/verification_v2
PY=python3   # clade_ids.py needs only the standard library
DB=$A/kraken2_db/standard_16gb_20250402
T=${SLURM_CPUS_PER_TASK:-12}
S=$(awk -F'\t' 'NR>1{print $2}' "$V/readcheck.tsv" | sort -u | sed -n "${SLURM_ARRAY_TASK_ID}p")
[[ -n "$S" ]] || { echo "no sample for task $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
W=$V/tmp/rc_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
K=$V/readcheck/kraken; mkdir -p "$K"
echo "[$(date '+%F %T')] $S on $(hostname -s)"
r1=$A/results/04_refined/$S.refined_1.fastq.gz; r2=$A/results/04_refined/$S.refined_2.fastq.gz

# 1. Kraken2 with per-read output
if [[ ! -s $K/$S.targets.k2.gz ]]; then
  kraken2 --db "$DB" --memory-mapping --threads "$T" --confidence 0.05 --paired --gzip-compressed \
          --report "$K/$S.report" --output "$W/out.k2" "$r1" "$r2" 2> "$K/$S.log"
  if cmp -s <(cut -f2- "$K/$S.report") <(cut -f2- "$A/results/05_kraken2/$S.kraken2.report"); then
    echo match > "$K/$S.report_check"
  else
    echo MISMATCH > "$K/$S.report_check"
  fi
  # keep only reads inside any target clade (taxid lists from the report)
  $PY "$V/scripts/clade_ids.py" "$K/$S.report" > "$W/clades.tsv"
  awk -F'\t' 'NR==FNR{t[$2]=$1; next} $1=="C" && ($3 in t){print t[$3]"\t"$2"\t"$3}' \
      "$W/clades.tsv" "$W/out.k2" | gzip > "$K/$S.targets.k2.gz"
  rm -f "$W/out.k2"
fi

# 2-5 per target listed for this sample
for tgt in $(awk -F'\t' -v s="$S" '$2==s{print $1}' "$V/readcheck.tsv"); do
  O=$V/readcheck/$tgt; mkdir -p "$O"
  [[ -s $O/$S.done ]] && continue
  zcat "$K/$S.targets.k2.gz" | awk -F'\t' -v t="$tgt" '$1==t{print $2}' > "$W/all.ids"
  n_all=$(wc -l < "$W/all.ids")
  shuf -n 20000 --random-source=<(yes) "$W/all.ids" > "$W/ids"
  seqkit grep -f "$W/ids" "$r1" > "$W/q_1.fq"; seqkit grep -f "$W/ids" "$r2" > "$W/q_2.fq"
  printf "%s\t%s\t%s\t%s\n" "$tgt" "$S" "$n_all" "$(wc -l < "$W/ids")" > "$O/$S.counts.tsv"

  # 3. competitive mapping; keep primary alignments only
  minimap2 -ax sr --secondary=no -t "$T" "$V/panel/panel.sr.mmi" "$W/q_1.fq" "$W/q_2.fq" 2>/dev/null \
    | samtools view -F 0x904 - \
    | awk -F'\t' '{nm=-1; for(i=12;i<=NF;i++) if($i~/^NM:i:/){split($i,a,":");nm=a[3]}
                   aln=0;q=0;n="";for(j=1;j<=length($6);j++){c=substr($6,j,1); if(c~/[0-9]/){n=n c;continue}
                   v=n+0;n=""; if(c~/[MI=X]/){aln+=v;q+=v} else if(c=="S"){q+=v}}
                   m=and($2,64)?1:2; split($3,g,"|"); print $1"\t"m"\t"g[1]"\t"$3"\t"$4"\t"aln"\t"q"\t"nm"\t"$5}' \
    | gzip > "$O/$S.panel.tsv.gz"

  # 4. relaxed host screen: mates that are host at div <= 0.15
  minimap2 -ax sr -t "$T" "$A/reference/host_v2/host_v2.sr.mmi" "$W/q_1.fq" "$W/q_2.fq" 2>/dev/null \
    | samtools view -h -F 0x900 - > "$W/host.sam"
  tot=$(samtools view -c "$W/host.sam")
  kept=$(MIN_COV=0.50 MAX_DIV=0.15 MIN_MAPQ=0 "$A/cockle-microbiome/bin/keep_nonhost.sh" < "$W/host.sam" | samtools view -c -)
  printf "%s\t%s\t%s\t%s\n" "$tgt" "$S" "$tot" "$kept" > "$O/$S.host_relaxed.tsv"
  rm -f "$W/host.sam"

  # 5. megablast of 50 mate-1 reads against local nt
  # no pipe into head here: with pipefail, the closed pipe (SIGPIPE) fails the task
  seqkit fq2fa "$W/q_1.fq" -o "$W/all.fa"
  seqkit shuffle -s 3 "$W/all.fa" -o "$W/sh.fa" 2>/dev/null
  seqkit head -n 50 "$W/sh.fa" -o "$W/b.fa"
  BLASTDB=${DB_DIR}/Blast_nt blastn -task megablast -db ${DB_DIR}/Blast_nt/nt -query "$W/b.fa" \
     -num_threads "$T" -max_target_seqs 10 -evalue 1e-5 \
     -outfmt "6 qseqid sacc staxids sscinames sskingdoms pident length qlen evalue bitscore" \
     -out "$O/$S.blast.tsv" 2> "$O/$S.blast.err" || echo "blast failed" >> "$O/$S.blast.err"
  grep -c '^>' "$W/b.fa" > "$O/$S.blast.nquery"
  echo done > "$O/$S.done"
  echo "[$(date '+%F %T')] $tgt $S: $n_all reads in clade"
done
echo "[$(date '+%F %T')] $S finished"
