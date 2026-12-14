#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# bench_blast.sbatch
# Purpose: Benchmark: how megablast against nt scales with chunk size and page
#          caching (measurement only).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/bench_blast.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# bench_blast.sbatch — how megablast vs nt scales with chunk size and caching
# -----------------------------------------------------------------------------
# Measurement only (results in verification_v3/bench/). One job, run in order:
#   dd   sequential read speed: shared nt volume (/slurm-databases) and a
#        large local file on this node's /scratch (O_DIRECT, cold)
#   q200 cold -> q200 again -> q1000 -> q4000 (warm) -> q4000 with -mt_mode 1
# The job's memory limit is large enough (MEM >= 800G) for nt to stay in THIS
# job's page cache: Slurm charges page cache to the job cgroup
# (ConstrainRAMSpace=yes), so a 48-64 GB task can never keep nt cached.
# Queries: drawn from the finished Kraken2-leg draws (kraken/*.blastq.fa).
# USE: sbatch -w slurm-406 -c 12 --mem=800G bench_blast.sbatch
# =============================================================================
#SBATCH --job-name=v3_bench
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=12
#SBATCH --mem=800G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/verification_v3/logs/test/bench_%j.out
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
A=${COCKLE_ROOT}
O=$A/verification_v3/bench; mkdir -p "$O"
NT=${NT:-${DB_DIR}/Blast_nt/nt}
export BLASTDB=$(dirname "$NT")
T=${SLURM_CPUS_PER_TASK:-12}
cp=$(awk -F: '$2=="memory"{print "/memory"$3; exit} $2==""{print $3; exit}' /proc/self/cgroup)
cg=/sys/fs/cgroup$cp
# page cache charged to this job (cgroup v1 or v2); NA if not readable
cache() { awk '$1=="file"||$1=="total_cache"{printf "%.1f", $2/2^30; f=1; exit} END{if(!f) printf "NA"}' "$cg/memory.stat" 2>/dev/null || echo NA; }
echo "node $(hostname -s) threads $T cgroup $cg"

cat "$A"/verification_v3/kraken/*.blastq.fa > "$O/all.fa"
seqkit shuffle -s 11 "$O/all.fa" -o "$O/sh.fa" 2>/dev/null
for n in 200 1000 4000; do seqkit head -n $n "$O/sh.fa" -o "$O/q$n.fa"; done
echo "queries available: $(grep -c '^>' "$O/all.fa")"

echo "== dd shared nt volume (3 GB, O_DIRECT)"
dd if=${DB_DIR}/Blast_nt/nt.120.nsq of=/dev/null bs=16M iflag=direct > "$O/dd_shared.txt" 2>&1 || dd if=${DB_DIR}/Blast_nt/nt.121.nsq of=/dev/null bs=16M > "$O/dd_shared.txt" 2>&1 || true
cat "$O/dd_shared.txt"
echo "== dd local scratch (5 GB of a 20 GB fastq, O_DIRECT)"
dd if=$A/fastq/ERR10682355_2.fastq.gz of=/dev/null bs=16M count=320 iflag=direct > "$O/dd_local.txt" 2>&1 || true
cat "$O/dd_local.txt"

run() {   # name query extra-args...
  local name=$1 q=$2; shift 2
  local t0; t0=$(date +%s.%N)
  blastn -task megablast -db "$NT" -query "$q" -num_threads "$T" -evalue 1e-5 -max_target_seqs 10 \
      -outfmt "6 qseqid sacc staxids pident length qlen evalue bitscore" -out "$O/$name.tsv" "$@" 2> "$O/$name.err"
  # wall seconds and CPU seconds of children (bash's `times` after the run)
  local w; w=$(awk -v a="$t0" -v b="$(date +%s.%N)" 'BEGIN{printf "%.0f", b-a}')
  local cpu; cpu=$(times | awk 'NR==2{split($1,u,"m"); split($2,s,"m"); printf "%.0f", u[1]*60+u[2]+s[1]*60+s[2]}')
  echo "wall_s=$w cum_child_cpu_s=$cpu" > "$O/$name.time"
  printf '%s\tqueries=%s\twith_hit=%s\t%s\tpage_cache_GB=%s\n' "$name" "$(grep -c '^>' "$q")" \
    "$(cut -f1 "$O/$name.tsv" | sort -u | wc -l)" "$(cat "$O/$name.time")" "$(cache)" | tee -a "$O/bench.tsv"
}
run q200_cold  "$O/q200.fa"
run q200_warm  "$O/q200.fa"
run q1000_warm "$O/q1000.fa"
run q4000_warm "$O/q4000.fa"
run q4000_warm_mt1 "$O/q4000.fa" -mt_mode 1
echo "done"
