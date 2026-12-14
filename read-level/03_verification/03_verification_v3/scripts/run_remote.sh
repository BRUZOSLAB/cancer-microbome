#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# run_remote.sh
# Purpose: From the login node: run one leg on one node (stage, submit, retry,
#          harvest with md5 checks).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/03_verification_v3/scripts/run_remote.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# run_remote.sh — run one leg on one node, results back on slurm-406
# -----------------------------------------------------------------------------
# Runs on the LOGIN node (only it sees every node's /scratch as /mnt/slurm-XXX).
#   0. todo = the items of LIST (samples) or CHUNKS (BLAST chunks) that have no
#      .done file in the archive yet  -> rerunning this script is the resume path
#   1. node != slurm-406: stage a mirror of exactly the inputs the leg needs to
#      <node>:/scratch/ahakimzadeh/v3_stage (same layout as the archive)
#   2. submit the leg there; wait; resubmit only the unfinished items, at most
#      MAX_RETRY times (a Kraken2 report mismatch or Kaiju table mismatch fails
#      the item every time: it stays missing and is reported, never dropped)
#   3. harvest: md5 manifest made on the mirror, rsync to the archive, md5 -c on
#      406; a manifest per harvest is kept in verification_v3/manifests/
#   4. delete the mirror only if every todo item finished, every harvested file
#      verified, and no other run_remote.sh still uses it (lock files)
# On slurm-406 itself the archive is used in place: no staging, no harvest.
#
# USE (from the login node, detached):
#   setsid nohup bash run_remote.sh kraken slurm-404 LIST=<file> > ../logs/rr_kraken_404.log 2>&1 &
#   setsid nohup bash run_remote.sh kaiju  slurm-404 LIST=<file> KAIJU_SPLIT=2 CPUS=14 > ... &
#   setsid nohup bash run_remote.sh blast  slurm-404 THROTTLE=4 CPUS=16 > ... &
# Options (KEY=VALUE after the node):
#   LIST=<file>      samples (kraken, kaiju); default units/samples.txt
#   CHUNKS=<file>    chunk names (blast); default $BLAST_SET/chunks.txt
#   BLAST_SET=<dir>  blast: query-set folder, blast (default) or blast_kaiju
#   CPUS, MEM        per task/job (defaults: kraken 8/40G, kaiju 32/240G, blast 12/48G)
#   THROTTLE         max concurrent array tasks (kraken 10, blast 2)
#   KAIJU_SPLIT      kaiju-multi jobs to split the todo list into (default 1)
#   MAX_RETRY        resubmissions of unfinished items (default 2)
#   NT_CACHE=1       blast: a 760G job keeps nt in the node's page cache (default
#                    design, see METHODS.md); tasks wait until nt is cached
#   NT_LOCAL=1       blast: copy nt to the node's scratch first (not recommended)
#   TIME             Slurm time limit override (e.g. 12:00:00)
# =============================================================================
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
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/mnt/slurm-406/ahakimzadeh/Alicia_nature_data}")"
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
DB_DIR="${DB_DIR:-/slurm-databases}"
# bash reads a script while running it: run from a private copy, so editing
# scripts/run_remote.sh during a (day-long) run cannot corrupt the run
if [[ -z ${RR_PRIVATE_COPY:-} ]]; then
  mkdir -p ${COCKLE_ROOT}/verification_v3/logs/rr
  c=${COCKLE_ROOT}/verification_v3/logs/rr/run_remote.$(date +%Y%m%dT%H%M%S).$$.sh
  cp "$0" "$c"
  RR_PRIVATE_COPY=1 exec bash "$c" "$@"
fi
STAGE=${1:?stage: kraken|kaiju|blast|kdraw}; NODE=${2:?node}; shift 2
for kv in "$@"; do export "${kv?}"; done
A=${COCKLE_ROOT}
V=$A/verification_v3
MAX_RETRY=${MAX_RETRY:-2}
TS=$(date +%Y%m%dT%H%M%S)
log() { echo "[$(date '+%F %T')] $*"; }
# squeue may time out: treat an error as "still busy", never as "finished"
busy() { local o; o=$(squeue -h -j "$1" -o %i 2>/dev/null) || o=err; [[ -n "$o" ]]; }
wait_jobs() { local j; for j in "$@"; do while busy "$j"; do sleep 120; done; done; }

if [[ $NODE == slurm-406 ]]; then
  M=$A; R=/scratch/${COCKLE_ROOT#/mnt/slurm-406/}; LOCAL=1   # R: slurm-406's own view of the archive
else
  M=/mnt/$NODE/ahakimzadeh/v3_stage; R=${SCRATCH_DIR}/v3_stage; LOCAL=0
fi
MV=$M/verification_v3
case $STAGE in
  kraken) OUTD=kraken; DONE=kraken.done; ITEMS=${LIST:-$V/units/samples.txt}; CPUS=${CPUS:-8};  MEM=${MEM:-40G};  THROTTLE=${THROTTLE:-10} ;;
  kaiju)  OUTD=kaiju;  DONE=kaiju.done;  ITEMS=${LIST:-$V/units/samples.txt}; CPUS=${CPUS:-32}; MEM=${MEM:-240G}; KAIJU_SPLIT=${KAIJU_SPLIT:-1} ;;
  kdraw)  OUTD=kaiju_draw; DONE=kdraw.done; ITEMS=${LIST:-$V/units/kaiju_only_samples.txt}; CPUS=${CPUS:-4}; MEM=${MEM:-40G}; THROTTLE=${THROTTLE:-10} ;;
  blast)  BLAST_SET=${BLAST_SET:-blast}; OUTD=$BLAST_SET/out; DONE=done; ITEMS=${CHUNKS:-$V/$BLAST_SET/chunks.txt}; CPUS=${CPUS:-12}; MEM=${MEM:-48G}; THROTTLE=${THROTTLE:-2} ;;
  *) echo "unknown stage $STAGE" >&2; exit 1 ;;
esac
[[ -s $ITEMS ]] || { echo "item list missing: $ITEMS" >&2; exit 1; }

# ---- 0. todo = items without a .done in the archive (resume)
mkdir -p "$V/logs/rr" "$V/manifests"
TODO=$V/logs/rr/todo_${STAGE}_${NODE}_$TS.txt
: > "$TODO"
while read -r it; do
  [[ -z $it ]] && continue
  [[ -s $V/$OUTD/$it.$DONE ]] || echo "$it" >> "$TODO"
done < "$ITEMS"
N=$(wc -l < "$TODO")
log "$STAGE on $NODE: $N of $(grep -c . "$ITEMS") items to do (list $TODO)"
[[ $N -gt 0 ]] || exit 0

# ---- 1. stage
LOCK=$M/.locks/$STAGE.$$
if [[ $LOCAL == 0 ]]; then
  mkdir -p "$M/.locks" "$M/results"/{04_refined,05_kraken2,07_kaiju} "$MV"/{scripts,units,taxonomy,logs,kraken,kaiju,kaiju_draw,blast/chunks,blast/out,${BLAST_SET:-blast}/chunks,${BLAST_SET:-blast}/out}
  touch "$LOCK"
  echo "$NODE" >> "$V/logs/rr/mirrors.txt"
  rsync -a "$V/scripts/" "$MV/scripts/"
  rsync -a "$V/units/" "$MV/units/"
  if [[ $STAGE == kdraw ]]; then rsync -a "$V/taxonomy/" "$MV/taxonomy/"; fi
  if [[ $STAGE == kraken || $STAGE == kaiju || $STAGE == kdraw ]]; then
    while read -r S; do
      rsync -a "$A/results/04_refined/$S.refined_1.fastq.gz" "$A/results/04_refined/$S.refined_2.fastq.gz" "$M/results/04_refined/"
      if [[ $STAGE == kraken || $STAGE == kdraw ]]; then rsync -a "$A/results/05_kraken2/$S.kraken2.report" "$M/results/05_kraken2/"; fi
      if [[ $STAGE == kdraw ]]; then rsync -a "$V/kaiju/$S.kaiju.C.tsv.gz" "$MV/kaiju/"; fi
      if [[ $STAGE == kaiju ]]; then rsync -a "$A/results/07_kaiju/$S.kaiju.species.tsv" "$M/results/07_kaiju/"; fi
    done < "$TODO"
    # verify the staged reads before spending compute on them
    ( cd "$A" && while read -r S; do echo "results/04_refined/$S.refined_1.fastq.gz"; echo "results/04_refined/$S.refined_2.fastq.gz"
        if [[ $STAGE == kdraw ]]; then echo "verification_v3/kaiju/$S.kaiju.C.tsv.gz"; echo "results/05_kraken2/$S.kraken2.report"; fi; done < "$TODO" \
        | xargs -r md5sum ) > "$MV/logs/staged_reads_$STAGE.$$.md5"
    ( cd "$M" && md5sum -c --quiet "$MV/logs/staged_reads_$STAGE.$$.md5" ) || { log "staged reads do not match the archive"; exit 1; }
  fi
  if [[ $STAGE == kraken || $STAGE == kdraw ]]; then
    rsync -a "$A/kraken2_db/standard_16gb_20250402" "$M/kraken2_db/"
    ( cd "$A" && md5sum kraken2_db/standard_16gb_20250402/*.k2d ) > "$MV/logs/staged_db.md5"
    ( cd "$M" && md5sum -c --quiet "$MV/logs/staged_db.md5" ) || { log "staged Kraken2 DB does not match"; exit 1; }
  fi
  if [[ $STAGE == blast ]]; then
    rsync -a "$V/$BLAST_SET/chunks.txt" "$V/$BLAST_SET/queries.tsv" "$MV/$BLAST_SET/"
    while read -r C; do rsync -a "$V/$BLAST_SET/chunks/$C.fa" "$MV/$BLAST_SET/chunks/"; done < "$TODO"
    if [[ ${NT_LOCAL:-0} == 1 ]]; then
      log "copying nt (717 GB) to $M/nt"
      rsync -a --exclude 'slurm-*.out' --exclude '*.sh' ${DB_DIR}/Blast_nt/ "$M/nt/"
      NT=$R/nt/nt
    fi
  fi
  log "staged to $M"
fi
NT=${NT:-${DB_DIR}/Blast_nt/nt}

# ---- 2. submit, wait, retry the unfinished
submit() {   # $1 = file with the items for this round; prints job ids
  local f=$1 n; n=$(wc -l < "$f")
  local rf=$R/verification_v3/logs/rr/$(basename "$f")
  mkdir -p "$MV/logs/rr"; [[ $LOCAL == 1 ]] || cp "$f" "$MV/logs/rr/"
  local t=(); [[ -n ${TIME:-} ]] && t=(--time="$TIME")
  case $STAGE in
    kraken) sbatch --parsable -w "$NODE" --array=1-"$n"%"$THROTTLE" -c "$CPUS" --mem="$MEM" "${t[@]}" \
              --export=ALL,A_ROOT=$R,LIST=$rf -o "$R/verification_v3/logs/kraken_%A_%a.out" "$V/scripts/02_kraken.sbatch" ;;
    kdraw)  sbatch --parsable -w "$NODE" --array=1-"$n"%"$THROTTLE" -c "$CPUS" --mem="$MEM" "${t[@]}" \
              --export=ALL,A_ROOT=$R,LIST=$rf -o "$R/verification_v3/logs/kdraw_%A_%a.out" "$V/scripts/02k_kaiju_draw.sbatch" ;;
    blast)  sbatch --parsable -w "$NODE" --array=1-"$n"%"$THROTTLE" -c "$CPUS" --mem="$MEM" "${t[@]}" \
              --export=ALL,A_ROOT=$R,CHUNKS=$rf,NT=$NT,NT_CACHE_WAIT=${NT_CACHE:-0},BLAST_SET=$BLAST_SET -o "$R/verification_v3/logs/blast_%A_%a.out" "$V/scripts/05_blast.sbatch" ;;
    kaiju)  # split into KAIJU_SPLIT shards of similar total size (largest first, lightest bin)
      local k shards=()
      for k in $(seq "$KAIJU_SPLIT"); do : > "$f.s$k"; shards+=("$f.s$k"); done
      while read -r S; do echo "$(stat -c %s "$A/results/04_refined/$S.refined_1.fastq.gz") $S"; done < "$f" | sort -k1,1nr \
        | awk -v n="$KAIJU_SPLIT" -v base="$f" '{b=1; for(i=2;i<=n;i++) if(tot[i]<tot[b]) b=i; tot[b]+=$1; print $2 >> (base ".s" b)}'
      for k in "${shards[@]}"; do
        [[ -s $k ]] || continue
        [[ $LOCAL == 1 ]] || cp "$k" "$MV/logs/rr/"
        sbatch --parsable -w "$NODE" -c "$CPUS" --mem="$MEM" "${t[@]}" \
          --export=ALL,A_ROOT=$R,LIST=$R/verification_v3/logs/rr/$(basename "$k") \
          -o "$R/verification_v3/logs/kaiju_%j.out" "$V/scripts/03_kaiju.sbatch"
      done ;;
  esac
}
missing_list() {   # items of $TODO without .done on the node side -> $1
  : > "$1"; while read -r it; do [[ -s $MV/$OUTD/$it.$DONE ]] || echo "$it" >> "$1"; done < "$TODO"
}
# blast + NT_CACHE=1: one job holds nt in this node's page cache for all rounds
CACHE_JID=
if [[ $STAGE == blast && ${NT_CACHE:-0} == 1 ]]; then
  rm -f "$MV/blast/nt_cache.$NODE.release" "$MV/blast/nt_cache.$NODE.ready"
  CACHE_JID=$(sbatch --parsable -w "$NODE" --export=ALL,A_ROOT=$R,NT=$NT \
              -o "$R/verification_v3/logs/ntcache_%j.out" "$V/scripts/05_nt_cache.sbatch")
  log "nt cache job $CACHE_JID on $NODE"
fi
# Items already finished on the node (e.g. by a run whose login-side script died)
# are not resubmitted: every round submits only what has no .done on the node.
round=0
nxt=$V/logs/rr/pending_${STAGE}_${NODE}_$TS.txt
while :; do
  missing_list "$nxt"
  left=$(wc -l < "$nxt")
  log "before round $round: $left of $N items without .done on $NODE"
  [[ $left -eq 0 || $round -gt $MAX_RETRY ]] && break
  cur=$V/logs/rr/round${round}_${STAGE}_${NODE}_$TS.txt
  cp "$nxt" "$cur"
  JIDS=$(submit "$cur" | tr '\n' ' ')
  log "round $round: submitted $JIDS on $NODE ($left items)"
  # shellcheck disable=SC2086
  wait_jobs $JIDS
  round=$((round + 1))
done

if [[ -n $CACHE_JID ]]; then
  touch "$MV/blast/nt_cache.$NODE.release"
  wait_jobs "$CACHE_JID"
  log "nt cache job $CACHE_JID released"
fi

# ---- 3. harvest (items that finished on the node)
ok=1
if [[ $LOCAL == 0 ]]; then
  MAN=$V/manifests/harvest_${STAGE}_${NODE}_$TS.md5
  ( cd "$MV" && while read -r it; do
      [[ -s $OUTD/$it.$DONE ]] || continue
      find "$OUTD" -maxdepth 1 -type f -name "$it.*" -print0 | xargs -0 -r md5sum
    done < "$TODO" ) > "$MAN"
  ( cd "$MV" && find "$OUTD" -maxdepth 1 -type f -name 'kaiju-multi_*.log' -print0 | xargs -0 -r md5sum ) >> "$MAN"
  cut -d' ' -f3- "$MAN" > "$MAN.files"
  mkdir -p "$V/$OUTD"
  rsync -a --files-from="$MAN.files" "$MV/" "$V/"
  ( cd "$V" && md5sum -c --quiet "$MAN" ) || ok=0
  # failed items: keep their diagnostics too (report diff, mismatch markers, logs)
  rsync -a "$MV/logs/" "$V/logs/node_${NODE}/"
  while read -r it; do
    find "$MV/$OUTD" -maxdepth 1 -type f -name "$it.*" -exec cp -p {} "$V/logs/node_${NODE}/" \;
  done < "$nxt"
  log "harvest: $(wc -l < "$MAN") files, md5 ok=$ok -> $MAN"
fi

# ---- 4. clean up
if [[ $LOCAL == 0 ]]; then
  rm -f "$LOCK"
  # a lock whose run_remote.sh process is gone (login node restart, killed) is stale
  others=0
  for l in "$M"/.locks/*; do
    [[ -e $l ]] || continue
    if kill -0 "${l##*.}" 2>/dev/null; then others=$((others + 1)); else rm -f "$l"; fi
  done
  if [[ $ok == 1 && $left -eq 0 && $others -eq 0 ]]; then
    rm -rf "$M"; log "removed mirror $M"
  else
    log "KEPT mirror $M (md5 ok=$ok, unfinished=$left, other runs using it=$others)"
  fi
fi
if [[ $left -gt 0 ]]; then
  log "UNFINISHED $STAGE items after $MAX_RETRY retries (investigate; see logs): $(tr '\n' ' ' < "$nxt")"
  exit 1
fi
log "$STAGE on $NODE complete"
