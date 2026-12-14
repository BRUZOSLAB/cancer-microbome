#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 03_kaiju.sbatch
# Purpose: Kaiju leg: kaiju-multi with per-read output; species table must
#          match results/07_kaiju.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/03_kaiju.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 03_kaiju.sbatch — Kaiju leg: per-read calls, one index load per batch
# -----------------------------------------------------------------------------
# kaiju-multi with exactly the parameters of cockle-microbiome/scripts/refine/
# 03_kaiju.sbatch (nr_euk index, 2023 nodes.dmp, defaults: greedy, -e 3, -m 11,
# -s 65, SEG on), now keeping the per-read output.
#   1. kaiju-multi over every sample of LIST not yet done (index loaded once).
#   2. Per sample: the classified lines (read_id, taxid) -> <S>.kaiju.C.tsv.gz.
#      Unclassified pairs are the reads absent from that file (the total is
#      recorded in <S>.kaiju.counts.tsv, so nothing is implicit).
#   3. Reproducibility check: kaiju2table species table of the new run vs
#      results/07_kaiju/<S>.kaiju.species.tsv (file-path column dropped,
#      rows sorted). MISMATCH -> the sample gets no .done, the job exits 1 at
#      the end, and the sample is listed in the log: rerun / investigate.
#   4. <S>.kaiju.done written last. Resubmitting the same LIST reruns only the
#      samples without .done.
#
# Needs a node with >= 240 GB free RAM (the index is ~187 GB).
# A (data root): archive on 406 by default, or a staged mirror (run_remote.sh).
# Output: $A/verification_v3/kaiju/<S>.{kaiju.C.tsv.gz,kaiju.counts.tsv,
#         kaiju.species.tsv,kaiju_check,kaiju.log,kaiju.done}, kaiju-multi_<job>.log
# USE: sbatch -w <node> -c 28 --export=ALL,A_ROOT=<root>,LIST=<file> 03_kaiju.sbatch
# =============================================================================
#SBATCH --job-name=v3_kaiju
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=32
#SBATCH --mem=240G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/ahakimzadeh/v3_kaiju_%j.out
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
A=${A_ROOT:-${COCKLE_ROOT}}
V=$A/verification_v3
R=$A/results/04_refined
OLD=$A/results/07_kaiju
O=$V/kaiju
NODES=${DB_DIR}/Kaiju/nodes.dmp
NAMES=${DB_DIR}/Kaiju/names.dmp
DB=${DB_DIR}/Kaiju/kaiju_db_nr_euk.fmi
T=${SLURM_CPUS_PER_TASK:-32}
: "${LIST:?LIST=sample list}"
mkdir -p "$O"; W=$V/tmp/kaiju_$SLURM_JOB_ID; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT

todo=(); missing=()
while read -r s; do
  [[ -z "$s" ]] && continue
  [[ -s "$O/$s.kaiju.done" ]] && continue
  if [[ -s "$R/$s.refined_1.fastq.gz" && -s "$R/$s.refined_2.fastq.gz" && -s "$OLD/$s.kaiju.species.tsv" ]]; then
    todo+=("$s")
  else
    missing+=("$s")
  fi
done < "$LIST"
echo "[$(date '+%F %T')] $(hostname -s): ${#todo[@]} to run, ${#missing[@]} with missing inputs: ${missing[*]:-none}"
[[ ${#missing[@]} -eq 0 ]] || { echo "inputs missing for ${missing[*]}" >&2; exit 1; }
[[ ${#todo[@]} -gt 0 ]] || exit 0

j() { local IFS=,; echo "$*"; }
i1=(); i2=(); out=()
for s in "${todo[@]}"; do i1+=("$R/$s.refined_1.fastq.gz"); i2+=("$R/$s.refined_2.fastq.gz"); out+=("$W/$s.kaiju.out"); done
kaiju-multi -t "$NODES" -f "$DB" -z "$T" -i "$(j "${i1[@]}")" -j "$(j "${i2[@]}")" -o "$(j "${out[@]}")" 2> "$W/kaiju-multi.log"
cp "$W/kaiju-multi.log" "$O/kaiju-multi_$SLURM_JOB_ID.log"
echo "[$(date '+%F %T')] kaiju-multi finished"

bad=()
for s in "${todo[@]}"; do
  f=$W/$s.kaiju.out
  [[ -s "$f" ]] || { echo "no kaiju output for $s" >&2; bad+=("$s"); continue; }
  kaiju2table -t "$NODES" -n "$NAMES" -r species -o "$W/$s.kaiju.species.tsv" "$f" 2> "$W/$s.kaiju.log"
  if cmp -s <(cut -f2- "$W/$s.kaiju.species.tsv" | sort) <(cut -f2- "$OLD/$s.kaiju.species.tsv" | sort); then
    echo match > "$W/$s.kaiju_check"
  else
    echo MISMATCH > "$W/$s.kaiju_check"
  fi
  awk -F'\t' -v s="$s" -v cf="$W/$s.kaiju.counts.tsv" 'BEGIN{OFS="\t"} {n++} $1=="C"{c++; print $2, $3}
       END{printf "sample\tpairs\tclassified\n%s\t%d\t%d\n", s, n, c > cf}' "$f" \
    | gzip -c > "$W/$s.kaiju.C.tsv.gz"
  gzip -t "$W/$s.kaiju.C.tsv.gz"
  mv "$W/$s.kaiju.C.tsv.gz" "$W/$s.kaiju.counts.tsv" "$W/$s.kaiju.species.tsv" "$W/$s.kaiju_check" "$W/$s.kaiju.log" "$O/"
  rm -f "$f"
  if [[ $(cat "$O/$s.kaiju_check") == match ]]; then
    printf '%s\t%s\t%s\n' "$s" "$(hostname -s)" "$(date '+%F %T')" > "$O/$s.kaiju.done"
  else
    echo "KAIJU TABLE MISMATCH for $s" >&2; bad+=("$s")
  fi
done
echo "[$(date '+%F %T')] DONE $(hostname -s): ${#todo[@]} run, ${#bad[@]} failed: ${bad[*]:-none}"
[[ ${#bad[@]} -eq 0 ]]
