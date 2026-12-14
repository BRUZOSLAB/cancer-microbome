#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# status.sh
# Purpose: Read-only progress report for every leg; writes the lists of missing
#          items.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/03_verification_v3/scripts/status.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# status.sh — per-stage completeness of the triple confirmation, in one place
# -----------------------------------------------------------------------------
# Read-only. Runs on the login node. Counts, for every stage, what is done in
# the archive on slurm-406 (the only place that counts), what failed, what is
# missing, and what is finished on a node mirror but not harvested yet.
# Writes the missing/failed item lists to verification_v3/status/ so a rerun
# (run_remote.sh ... LIST=status/kraken_missing.txt) picks up exactly those.
# Exit 0 only when every stage is complete and the combined table exists.
# USE: bash status.sh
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
A=${COCKLE_ROOT}
V=$A/verification_v3
ST=$V/status; mkdir -p "$ST"
SAMPLES=$V/units/samples.txt
[[ -s $SAMPLES ]] || { echo "units not built (01_units.py)"; exit 1; }
NS=$(grep -c . "$SAMPLES")
NG=$(awk -F'\t' 'NR>1 && $2=="genus"' "$V/units/units.tsv" | wc -l)
NSP=$(awk -F'\t' 'NR>1 && $2=="species"' "$V/units/units.tsv" | wc -l)
echo "== $(date '+%F %T')  verification_v3 status"
echo "units      : $NS samples, $NG genus + $NSP species units"
all_ok=1

# ---- Kraken2 leg
: > "$ST/kraken_missing.txt"; : > "$ST/kraken_mismatch.txt"; kd=0
while read -r S; do
  if [[ -s $V/kraken/$S.kraken.done ]]; then kd=$((kd + 1))
  else
    echo "$S" >> "$ST/kraken_missing.txt"
    if [[ -s $V/kraken/$S.report_check && $(cat "$V/kraken/$S.report_check") != match ]]; then echo "$S" >> "$ST/kraken_mismatch.txt"; fi
  fi
done < "$SAMPLES"
echo "kraken2    : done $kd / $NS   missing $(wc -l < "$ST/kraken_missing.txt")   report MISMATCH $(wc -l < "$ST/kraken_mismatch.txt")"
[[ $kd -eq $NS ]] || all_ok=0

# ---- Kaiju leg
: > "$ST/kaiju_missing.txt"; : > "$ST/kaiju_mismatch.txt"; jd=0
while read -r S; do
  if [[ -s $V/kaiju/$S.kaiju.done ]]; then jd=$((jd + 1))
  else
    echo "$S" >> "$ST/kaiju_missing.txt"
    if [[ -s $V/kaiju/$S.kaiju_check && $(cat "$V/kaiju/$S.kaiju_check") != match ]]; then echo "$S" >> "$ST/kaiju_mismatch.txt"; fi
  fi
done < "$SAMPLES"
echo "kaiju      : done $jd / $NS   missing $(wc -l < "$ST/kaiju_missing.txt")   table MISMATCH $(wc -l < "$ST/kaiju_mismatch.txt")"
[[ $jd -eq $NS ]] || all_ok=0

# ---- BLAST leg
: > "$ST/blast_missing.txt"
if [[ -s $V/blast/chunks.txt ]]; then
  NC=$(grep -c . "$V/blast/chunks.txt"); NQ=$(( $(wc -l < "$V/blast/queries.tsv") - 1 )); bd=0; qd=0
  while read -r C; do
    if [[ -s $V/blast/out/$C.done ]]; then bd=$((bd + 1)); qd=$((qd + $(awk -F'\t' 'NR==2{print $2}' "$V/blast/out/$C.done")))
    else echo "$C" >> "$ST/blast_missing.txt"; fi
  done < "$V/blast/chunks.txt"
  echo "blast      : chunks done $bd / $NC   queries done $qd / $NQ   missing chunks $(wc -l < "$ST/blast_missing.txt")"
  [[ $bd -eq $NC ]] || all_ok=0
else
  echo "blast      : not prepared (04_blast_prep.py runs after the Kraken2 leg is complete)"; all_ok=0
fi

# ---- Kaiju-only units (01b, 02k, 04k, blast_kaiju, 06k; METHODS.md)
if [[ -s $V/units/kaiju_only_samples.txt ]]; then
  NKS=$(grep -c . "$V/units/kaiju_only_samples.txt")
  : > "$ST/kdraw_missing.txt"; kdd=0
  while read -r S; do
    if [[ -s $V/kaiju_draw/$S.kdraw.done ]]; then kdd=$((kdd + 1)); else echo "$S" >> "$ST/kdraw_missing.txt"; fi
  done < "$V/units/kaiju_only_samples.txt"
  echo "kaiju-only : draw done $kdd / $NKS samples ($(( $(wc -l < "$V/units/kaiju_only_units.tsv") - 1 )) units)"
  [[ $kdd -eq $NKS ]] || all_ok=0
  if [[ -s $V/blast_kaiju/chunks.txt ]]; then
    NKC=$(grep -c . "$V/blast_kaiju/chunks.txt"); kbd=0
    while read -r C; do [[ -s $V/blast_kaiju/out/$C.done ]] && kbd=$((kbd + 1)); done < "$V/blast_kaiju/chunks.txt"
    echo "kaiju-only : blast chunks done $kbd / $NKC"
    [[ $kbd -eq $NKC ]] || all_ok=0
  else
    echo "kaiju-only : blast not prepared (04k_blast_prep.py)"; all_ok=0
  fi
  if [[ -s $V/confirmation_kaiju/confirmation_long.tsv ]]; then
    echo "kaiju-only : combine $(( $(wc -l < "$V/confirmation_kaiju/confirmation_long.tsv") - 1 )) rows"
  else
    echo "kaiju-only : combine not built (06k_combine_kaiju.py)"; all_ok=0
  fi
fi

# ---- combined table
if [[ -s $V/confirmation/confirmation_long.tsv && -s $V/confirmation/params.json ]]; then
  rows=$(( $(wc -l < "$V/confirmation/confirmation_long.tsv") - 1 ))
  echo "combine    : confirmation_long.tsv $rows rows for $((NG + NSP)) units"
  [[ $rows -eq $((NG + NSP)) ]] || all_ok=0
else
  echo "combine    : not built"; all_ok=0
fi

# ---- node mirrors: finished but not yet harvested. Only nodes run_remote.sh
# staged to (logs/rr/mirrors.txt): globbing /mnt/slurm-* can hang on automounts.
touch "$V/logs/rr/mirrors.txt"
for node in $(sort -u "$V/logs/rr/mirrors.txt"); do
  m=/mnt/$node/ahakimzadeh/v3_stage
  timeout 30 test -d "$m" || continue
  nk=$(find "$m/verification_v3/kraken" -maxdepth 1 -name '*.kraken.done' 2>/dev/null | wc -l)
  nj=$(find "$m/verification_v3/kaiju" -maxdepth 1 -name '*.kaiju.done' 2>/dev/null | wc -l)
  nb=$(find "$m/verification_v3/blast/out" -maxdepth 1 -name '*.done' 2>/dev/null | wc -l)
  nl=$(find "$m/.locks" -type f 2>/dev/null | wc -l)
  echo "mirror     : $m  kraken $nk  kaiju $nj  blast $nb done on node; active runs $nl"
done

# ---- queue
q=$(squeue -h -u "$USER" -o "%i %j %N %T %M" 2>/dev/null) || q="(squeue unavailable)"
echo "queue      :"; printf '%s\n' "$q" | grep -E 'v3_|unavailable' | sed 's/^/  /' || echo "  no v3 jobs"
echo "lists      : $ST/{kraken,kaiju,blast}_missing.txt, *_mismatch.txt"
if [[ $all_ok == 1 ]]; then echo "ALL COMPLETE"; else echo "INCOMPLETE"; exit 1; fi
