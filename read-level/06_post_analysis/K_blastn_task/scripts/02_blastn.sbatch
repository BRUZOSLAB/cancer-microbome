#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02_blastn.sbatch
# Purpose: blastn -task blastn of one query chunk against nt; same db and
#          settings as verification_v3/scripts/05_blast.sbatch except the task
#          (megablast -> blastn, word size 28 -> 11). Runs on node-local
#          scratch (staged copy). SET: folder with chunks.txt and chunks/
#          (pilot or .). Output: $W/$SET/blastn_out/<chunk>.{tsv.gz,done,err}
#          USE: sbatch -w slurm-104 --array=1-N%K --export=ALL,SET=pilot
#          02_blastn.sbatch
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/K_blastn_task" && sbatch scripts/02_blastn.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/K_blastn_task/scripts/02_blastn.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 02_blastn.sbatch - blastn -task blastn of one query chunk against nt; same db and settings as
# verification_v3/scripts/05_blast.sbatch except the task (megablast -> blastn, word size 28 -> 11).
# Runs on node-local scratch (staged copy). SET: folder with chunks.txt and chunks/ (pilot or .).
# Output: $W/$SET/blastn_out/<chunk>.{tsv.gz,done,err}
# USE: sbatch -w slurm-104 --array=1-N%K --export=ALL,SET=pilot 02_blastn.sbatch
#SBATCH --job-name=blastn_task
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/ahakimzadeh/K_blastn_task/logs/blastn_%A_%a.out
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
DB_DIR="${DB_DIR:-/slurm-databases}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
W=${SCRATCH_DIR}/K_blastn_task/${SET:-.}
NT=${DB_DIR}/Blast_nt/nt
export BLASTDB=$(dirname "$NT")
T=${SLURM_CPUS_PER_TASK:-8}
C=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$W/chunks.txt")
[[ -n "$C" ]] || { echo "no chunk at line $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
O=$W/blastn_out; mkdir -p "$O"
if [[ -s $O/$C.done ]]; then echo "$C already done"; exit 0; fi
Q=$W/chunks/$C.fa
nq=$(grep -c '^>' "$Q")
echo "[$(date '+%F %T')] $C ($nq queries) on $(hostname -s), $(blastn -version | head -1), $T threads"
t0=$(date +%s)
blastn -task blastn -db "$NT" -query "$Q" -num_threads "$T" \
       -evalue 1e-5 -max_target_seqs 10 \
       -outfmt "6 qseqid sacc staxids pident length qlen evalue bitscore" \
       -out "$O/$C.tsv.part" 2> "$O/$C.err"
awk -F'\t' 'NF!=8{bad=1} END{exit bad}' "$O/$C.tsv.part" || { echo "malformed BLAST output" >&2; exit 1; }
nh=$(cut -f1 "$O/$C.tsv.part" | sort -u | wc -l)
gzip -c "$O/$C.tsv.part" > "$O/$C.tsv.gz" && gzip -t "$O/$C.tsv.gz" && rm "$O/$C.tsv.part"
printf 'chunk\tqueries\tqueries_with_hit\tseconds\thost\tthreads\tdb\tfinished\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
       "$C" "$nq" "$nh" "$(( $(date +%s) - t0 ))" "$(hostname -s)" "$T" "$NT" "$(date '+%F %T')" > "$O/$C.done"
echo "[$(date '+%F %T')] DONE $C: $nh / $nq with a hit, $(( $(date +%s) - t0 )) s"
