#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# run_readcheck_remote.sh
# Purpose: From the login node: stage inputs to another node, run 03_readcheck
#          there, harvest and md5-verify the results, then run 05_summarise.py.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/02_verification_v2/scripts/run_readcheck_remote.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v2/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# run_readcheck_remote.sh — run 03_readcheck on another node, results back on 406
# -----------------------------------------------------------------------------
# Runs on the LOGIN node (only it sees every node's /scratch as /mnt/slurm-XXX).
#   1. stage a mirror of the inputs to <node>:/scratch/ahakimzadeh/verify_stage
#   2. wait for the panel index on 406, stage it, submit the array on <node>
#   3. wait for the array, harvest readcheck/ and logs to 406, verify by md5
#   4. delete the staged mirror only if every target x sample finished and
#      every harvested file matches
#   5. when the noise-floor job is also done, run 05_summarise.py on 406
# USE: setsid nohup bash run_readcheck_remote.sh slurm-102 > ../logs/remote.log 2>&1 &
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
NODE=${1:?node}
A=${COCKLE_ROOT}
V=$A/verification_v2
M=/mnt/$NODE/ahakimzadeh/verify_stage          # the mirror, seen from the login node
R=${SCRATCH_DIR}/verify_stage            # the same mirror, seen from $NODE
log() { echo "[$(date '+%F %T')] $*"; }

log "staging to $M"
mkdir -p "$M"/{results/04_refined,results/05_kraken2,reference/host_v2,cockle-microbiome/bin,verification_v2/{scripts,panel,logs}}
while read -r S; do
  rsync -a "$A/results/04_refined/$S.refined_1.fastq.gz" "$A/results/04_refined/$S.refined_2.fastq.gz" "$M/results/04_refined/"
  rsync -a "$A/results/05_kraken2/$S.kraken2.report" "$M/results/05_kraken2/"
done < "$V/readcheck_samples.txt"
rsync -a "$A/kraken2_db/standard_16gb_20250402" "$M/kraken2_db/"
rsync -a "$A/reference/host_v2/host_v2.sr.mmi" "$M/reference/host_v2/"
rsync -a "$A/cockle-microbiome/bin/keep_nonhost.sh" "$M/cockle-microbiome/bin/"
rsync -a "$V/readcheck.tsv" "$M/verification_v2/"
rsync -a "$V/scripts/" "$M/verification_v2/scripts/"
log "inputs staged"

until [[ -s $V/panel/PANEL_DONE ]]; do sleep 60; done
rsync -a "$V/panel/panel.sr.mmi" "$V/panel/genomes.tsv" "$V/panel/msa.bed" "$M/verification_v2/panel/"
# verify the big inputs before spending compute on them
( cd "$A" && md5sum kraken2_db/standard_16gb_20250402/*.k2d reference/host_v2/host_v2.sr.mmi ) > "$M/inputs.md5"
( cd "$V" && md5sum panel/panel.sr.mmi ) | sed 's#  panel/#  verification_v2/panel/#' >> "$M/inputs.md5"
( cd "$M" && md5sum -c --quiet inputs.md5 ) || { log "staged inputs do not match"; exit 1; }
log "panel staged and inputs verified"

N=$(wc -l < "$V/readcheck_samples.txt")
JID=$(sbatch --parsable -w "$NODE" --array=1-"$N" -c 8 --mem=32G \
      --export=ALL,A_ROOT=$R \
      -o "$R/verification_v2/logs/readcheck_%A_%a.out" \
      "$V/scripts/03_readcheck.sbatch")
log "submitted $JID on $NODE ($N samples)"
while squeue -h -j "$JID" 2>/dev/null | grep -q .; do sleep 120; done
log "array $JID finished"

mkdir -p "$V/readcheck" "$V/logs"
rsync -a "$M/verification_v2/readcheck/" "$V/readcheck/"
rsync -a "$M/verification_v2/logs/" "$V/logs/"
( cd "$M/verification_v2" && find readcheck -type f -print0 | sort -z | xargs -0 md5sum ) > "$V/readcheck.MD5SUMS"
( cd "$V" && md5sum -c --quiet readcheck.MD5SUMS ) && ok=1 || ok=0
want=$(awk 'NR>1' "$V/readcheck.tsv" | wc -l)
got=$(find "$V/readcheck" -name '*.done' | wc -l)
log "harvest md5 ok=$ok; finished target x sample $got / $want"
if [[ $ok == 1 && $got == "$want" ]]; then
  rm -rf "$M"
  log "removed staged mirror $M"
else
  log "KEPT $M for inspection"
fi

until [[ -s $V/noise/DONE ]]; do sleep 120; done
"$A/envs/atlas/bin/python" "$V/scripts/05_summarise.py" > "$V/logs/summarise.log" 2>&1 \
  && log "summary written: $V/REPORT.md" || log "05_summarise.py failed, see logs/summarise.log"
