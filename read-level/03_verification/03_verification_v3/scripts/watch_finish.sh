#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# watch_finish.sh
# Purpose: From the login node: watch the running legs, rerun failed launchers
#          once, then run 06_combine.py and make_atlas.py.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/03_verification_v3/scripts/watch_finish.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# watch_finish.sh — watch the running legs, resume failed runs, then combine
# -----------------------------------------------------------------------------
# Runs detached on the login node. Every 5 min: one status line per launcher to
# logs/watch.log. A launcher whose log ends in UNFINISHED (or that died without
# "complete") is rerun once with the same arguments (run_remote.sh resumes from
# .done files). When status.sh reports every leg complete: 06_combine.py on
# slurm-406, then atlas/make_atlas.py. Writes logs/watch.DONE or
# logs/watch.FAILED at the end.
# USE: setsid nohup bash watch_finish.sh > ../logs/watch.out 2>&1 < /dev/null &
# =============================================================================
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
COCKLE_ROOT="$(_here "${COCKLE_ROOT:-/mnt/slurm-406/ahakimzadeh/Alicia_nature_data}")"
A=${COCKLE_ROOT}
V=$A/verification_v3; S=$V/scripts; L=$V/logs; W=$L/watch.log
PY=$A/envs/atlas/bin/python
log() { echo "[$(date '+%F %T')] $*" >> "$W"; }
rm -f "$L/watch.DONE" "$L/watch.FAILED"

# log file | run_remote.sh arguments
RUNS=(
  "rr_kaiju_redo_103.log|kaiju slurm-103 LIST=$V/work/kaiju_redo_00.txt KAIJU_SPLIT=2 CPUS=60 MEM=240G"
  "rr_kaiju_redo_104.log|kaiju slurm-104 LIST=$V/work/kaiju_redo_01.txt KAIJU_SPLIT=2 CPUS=60 MEM=240G"
  "rr_kaiju_redo_105.log|kaiju slurm-105 LIST=$V/work/kaiju_redo_02.txt KAIJU_SPLIT=2 CPUS=60 MEM=240G"
  "rr_kaiju_redo_106.log|kaiju slurm-106 LIST=$V/work/kaiju_redo_03.txt KAIJU_SPLIT=2 CPUS=60 MEM=240G"
  "rr_blast_103.log|blast slurm-103 CHUNKS=$V/work/blast_chunks_00.txt NT_CACHE=1 THROTTLE=2 CPUS=16 MEM=48G"
  "rr_blast_104.log|blast slurm-104 CHUNKS=$V/work/blast_chunks_01.txt NT_CACHE=1 THROTTLE=2 CPUS=16 MEM=48G"
  "rr_blast_105.log|blast slurm-105 CHUNKS=$V/work/blast_chunks_02.txt NT_CACHE=1 THROTTLE=2 CPUS=16 MEM=48G"
  "rr_blast_106.log|blast slurm-106 CHUNKS=$V/work/blast_chunks_03.txt NT_CACHE=1 THROTTLE=2 CPUS=16 MEM=48G"
)
declare -A RETRIED

running() {   # is a run_remote.sh launcher for this stage + node alive? ($1 = "stage node")
  local sn=$1 p c
  for p in $(ps -u "$USER" -o pid=); do
    c=$( { tr '\0' ' ' < /proc/$p/cmdline; } 2>/dev/null ) || continue
    [[ $c == "bash $L/rr/run_remote."*".sh $sn "* ]] && return 0
  done
  return 1
}
declare -A GONE

log "watcher started (pid $$)"
while :; do
  active=0
  for r in "${RUNS[@]}"; do
    lf=${r%%|*}; args=${r#*|}
    key=$(echo "$args" | cut -d' ' -f1-2)
    if running "$(echo "$args" | cut -d' ' -f1-2)"; then
      GONE[$key]=0; active=$((active + 1)); continue
    fi
    if tail -n1 "$L/$lf" 2>/dev/null | grep -q " complete$"; then continue; fi
    # a launcher must be absent on two checks in a row before it is rerun
    GONE[$key]=$(( ${GONE[$key]:-0} + 1 ))
    if [[ ${GONE[$key]} -lt 2 ]]; then active=$((active + 1)); continue; fi
    if [[ -z ${RETRIED[$key]:-} ]]; then
      RETRIED[$key]=1
      log "RERUN $lf (last line: $(tail -n1 "$L/$lf" 2>/dev/null))"
      mv "$L/$lf" "$L/$lf.try1" 2>/dev/null
      # shellcheck disable=SC2086
      ( cd "$S" && setsid nohup bash run_remote.sh $args > "$L/$lf" 2>&1 < /dev/null & )
      active=$((active + 1))
    else
      log "GAVE UP on $lf after one rerun: $(tail -n1 "$L/$lf")"
    fi
  done
  st=$(timeout 300 bash "$S/status.sh" 2>&1)
  log "active launchers $active | $(printf '%s\n' "$st" | grep -E '^(kraken2|kaiju|blast) ' | tr -s ' ' | tr '\n' '|')"
  if printf '%s\n' "$st" | grep -qE '^kraken2 .*done 563 / 563' \
     && printf '%s\n' "$st" | grep -qE '^kaiju .*done 563 / 563' \
     && printf '%s\n' "$st" | grep -qE '^blast .*missing chunks 0$' \
     && [[ $active -eq 0 ]]; then
    break
  fi
  [[ $active -eq 0 ]] && { log "no launcher alive and legs incomplete"; printf '%s\n' "$st" >> "$W"; touch "$L/watch.FAILED"; exit 1; }
  sleep 300
done

log "all legs done: running 06_combine.py"
# Runs here on the login node: slurm-406 itself sees the archive as /scratch, not
# /mnt/slurm-406 (an srun there with these paths fails). Light job (~2 min, ~2 GB read).
if ! ( cd "$S" && nice -n 19 "$PY" 06_combine.py --jobs 8 ) > "$L/combine.log" 2>&1; then
  log "06_combine.py FAILED (see logs/combine.log)"; touch "$L/watch.FAILED"; exit 1
fi
log "combine done; building atlas v4"
if ! ( cd "$A/atlas" && nice -n 19 "$PY" make_atlas.py ) > "$L/atlas_v4.log" 2>&1; then
  log "make_atlas.py FAILED (see logs/atlas_v4.log)"; touch "$L/watch.FAILED"; exit 1
fi
log "atlas v4 built"
touch "$L/watch.DONE"
