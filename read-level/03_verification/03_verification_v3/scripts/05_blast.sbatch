#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 05_blast.sbatch
# Purpose: BLAST leg: megablast of one query chunk against nt.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/05_blast.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 05_blast.sbatch — BLAST leg: megablast of one query chunk against nt
# -----------------------------------------------------------------------------
# One array task per chunk (line N of blast/chunks.txt, made by 04_blast_prep.py).
# Throttle the array (%K) so the shared nt file system is not saturated.
#   megablast, evalue 1e-5, max_target_seqs 10, as verification_v2 did, with
#   staxids/bitscore/pident and the alignment and query lengths.
# A query without any hit writes no line; that is recorded, not implied: the
# .done file carries the number of queries in the chunk and the number with a
# hit, and 06_combine.py counts every query of every chunk.
# A chunk with a .done file is skipped: resubmitting reruns only missing chunks.
#
# NT: the nt alias to search. Default the shared copy (/slurm-databases/Blast_nt/nt);
# run_remote.sh can point it at a node-local copy (NT_LOCAL=1, see RUNBOOK.md).
# BLAST_SET: the query-set folder under verification_v3 (default blast; the
# Kaiju-only units use blast_kaiju, made by 04k_blast_prep.py). The nt cache
# marker always lives in blast/, shared by both sets.
# Output: $A/verification_v3/$BLAST_SET/out/<chunk>.{tsv.gz,done,err}
# USE: sbatch -w <node> --array=1-N%K --export=ALL,A_ROOT=<root> 05_blast.sbatch
#      (optionally CHUNKS=<file> with a subset of chunk names, one per line)
# =============================================================================
#SBATCH --job-name=v3_blast
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/ahakimzadeh/v3_blast_%A_%a.out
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
B=$A/verification_v3/${BLAST_SET:-blast}
BC=$A/verification_v3/blast
NT=${NT:-${DB_DIR}/Blast_nt/nt}
export BLASTDB=$(dirname "$NT")          # taxdb.btd/bti live next to nt
T=${SLURM_CPUS_PER_TASK:-8}
C=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${CHUNKS:-$B/chunks.txt}")
[[ -n "$C" ]] || { echo "no chunk at line $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
O=$B/out; mkdir -p "$O"
if [[ -s $O/$C.done ]]; then echo "$C already done"; exit 0; fi
Q=$B/chunks/$C.fa
[[ -s $Q ]] || { echo "chunk missing: $Q" >&2; exit 1; }
W=$A/verification_v3/tmp/bl_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
# with a cache job on this node (05_nt_cache.sbatch), start only once nt is cached,
# so the pages are charged to the cache job and not to this task (max 3 h wait)
if [[ ${NT_CACHE_WAIT:-0} == 1 ]]; then
  for _ in $(seq 180); do [[ -e $BC/nt_cache.$(hostname -s).ready ]] && break; sleep 60; done
  [[ -e $BC/nt_cache.$(hostname -s).ready ]] || echo "WARNING: nt cache not ready, searching anyway (slower)" >&2
fi
nq=$(grep -c '^>' "$Q")
echo "[$(date '+%F %T')] $C ($nq queries) on $(hostname -s), db $NT, $T threads"
t0=$(date +%s)

blastn -task megablast -db "$NT" -query "$Q" -num_threads "$T" \
       -evalue 1e-5 -max_target_seqs 10 \
       -outfmt "6 qseqid sacc staxids pident length qlen evalue bitscore" \
       -out "$W/$C.tsv" 2> "$W/$C.err"

# sanity: 8 columns on every line, every qseqid belongs to this chunk
awk -F'\t' 'NF!=8{bad=1} END{exit bad}' "$W/$C.tsv" || { echo "malformed BLAST output" >&2; exit 1; }
grep '^>' "$Q" | cut -c2- | sort > "$W/q.ids"
cut -f1 "$W/$C.tsv" | sort -u > "$W/hit.ids"
if [[ -n $(comm -13 "$W/q.ids" "$W/hit.ids") ]]; then echo "hits for queries not in $C" >&2; exit 1; fi
nh=$(wc -l < "$W/hit.ids")

gzip -c "$W/$C.tsv" > "$W/$C.tsv.gz"; gzip -t "$W/$C.tsv.gz"
mv "$W/$C.tsv.gz" "$W/$C.err" "$O/"
printf 'chunk\tqueries\tqueries_with_hit\tseconds\thost\tthreads\tdb\tfinished\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
       "$C" "$nq" "$nh" "$(( $(date +%s) - t0 ))" "$(hostname -s)" "$T" "$NT" "$(date '+%F %T')" > "$O/$C.done"
echo "[$(date '+%F %T')] DONE $C: $nh / $nq queries with a hit, $(( $(date +%s) - t0 )) s"
