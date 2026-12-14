#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 05_nt_cache.sbatch
# Purpose: Hold BLAST nt in the node's page cache while the BLAST array runs.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/05_nt_cache.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 05_nt_cache.sbatch — keep nt in the node's page cache while the BLAST array runs
# -----------------------------------------------------------------------------
# Why: megablast reads the whole of nt (681 GB of .nsq) for every query batch.
# Slurm charges page cache to the job that first reads a page (cgroup,
# ConstrainRAMSpace=yes). A 64 GB BLAST task therefore evicts nt as fast as it
# reads it, and every chunk streams nt from /slurm-databases again (~26 min for
# 200 reads, I/O-bound at ~1.5 of 12 cores).
# This job asks Slurm for the memory honestly (MEM >= 760G), reads nt once, so
# the pages are charged here, and then stays alive (sleeping) until the release
# file appears (run_remote.sh writes it when the BLAST rounds are over) or the
# time limit ends; scancel is also safe. Array tasks on the same node then map
# the cached pages without being charged for them, and run CPU-bound.
# If the cache is lost anyway (node memory pressure), BLAST still gives the same
# results, only slower.
# Writes $A/verification_v3/blast/nt_cache.<node>.ready when nt is cached;
# 05_blast.sbatch (NT_CACHE_WAIT=1) waits for it before searching.
# Release: $A/verification_v3/blast/nt_cache.<node>.release
# USE: sbatch -w <node> 05_nt_cache.sbatch
#      (run_remote.sh blast <node> NT_CACHE=1 does all of this)
# =============================================================================
#SBATCH --job-name=v3_ntcache
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=2
#SBATCH --mem=760G
#SBATCH --time=3-00:00:00
#SBATCH --output=/scratch/ahakimzadeh/v3_ntcache_%j.out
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
A=${A_ROOT:-${COCKLE_ROOT}}
NT=${NT:-${DB_DIR}/Blast_nt/nt}
D=$(dirname "$NT"); P=$(basename "$NT")
F=$A/verification_v3/blast/nt_cache.$(hostname -s).ready
REL=$A/verification_v3/blast/nt_cache.$(hostname -s).release
rm -f "$F"
t0=$(date +%s)
# the files megablast touches: sequences, headers, indexes, taxonomy (LMDB)
find "$D" -maxdepth 1 -type f \( -name "$P.*.nsq" -o -name "$P.*.nhr" -o -name "$P.*.nin" \
     -o -name "$P.n*" -o -name 'taxdb.bt*' \) -print0 | xargs -0 -n 8 -P 2 cat > /dev/null
echo "[$(date '+%F %T')] nt read into cache in $(( $(date +%s) - t0 )) s on $(hostname -s)"
date '+%F %T' > "$F"
# stay alive (holding the charge for the cached pages) until released
until [[ -e $REL ]]; do sleep 120; done
rm -f "$F" "$REL"
echo "[$(date '+%F %T')] released"
