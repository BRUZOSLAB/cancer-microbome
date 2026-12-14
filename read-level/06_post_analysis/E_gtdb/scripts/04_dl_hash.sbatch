#!/bin/bash
# ------------------------------------------------------------------------------
# 04_dl_hash.sbatch
# Purpose: Download hash.k2d of the prebuilt GTDB r226 Kraken2 index (Langmead
#          AWS collection, k2_gtdb_genome_reps_20250609) as 80 byte ranges.
#          Each range goes to a part file, is size-checked, then written into
#          hash.k2d at its offset; the part is deleted. The institute proxy
#          limits each stream to ~2.1-2.5 MB/s, hence an array (%16).
#          Whole-file md5 is checked afterwards (05_md5.sbatch).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/E_gtdb" && sbatch scripts/04_dl_hash.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/E_gtdb/scripts/04_dl_hash.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# Download hash.k2d of the prebuilt GTDB r226 Kraken2 index (Langmead AWS collection,
# k2_gtdb_genome_reps_20250609) as 80 byte ranges. Each range goes to a part file,
# is size-checked, then written into hash.k2d at its offset; the part is deleted.
# The institute proxy limits each stream to ~2.1-2.5 MB/s, hence an array (%16).
# Whole-file md5 is checked afterwards (05_md5.sbatch).
#SBATCH --job-name=t8_dl
#SBATCH --partition=slurm
#SBATCH -w slurm-406
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=02:30:00
#SBATCH --array=0-79%16
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/E_gtdb/logs/dl/%x_%A_%a.out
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
D=${COCKLE_ROOT}/analysis_20261016/E_gtdb/db/k2_gtdb_r226_20250609
U=https://genome-idx.s3.amazonaws.com/kraken/gtdb_genome_reps_20250609/hash.k2d
TOTAL=691496649904; N=80
CH=$(( (TOTAL + N - 1) / N ))
i=$SLURM_ARRAY_TASK_ID
s=$(( i * CH )); e=$(( s + CH - 1 )); (( e >= TOTAL )) && e=$(( TOTAL - 1 ))
want=$(( e - s + 1 ))
mkdir -p $D/chunks
[[ -f $D/chunks/$i.done ]] && { echo "chunk $i already done"; exit 0; }
P=$D/chunks/$i.part
for try in 1 2 3 4; do
  have=0; [[ -f $P ]] && have=$(stat -c %s $P)
  if (( have < want )); then
    curl -sS --retry 5 --retry-delay 15 -r $((s+have))-$e $U >> $P || true
  fi
  have=$(stat -c %s $P)
  (( have == want )) && break
  echo "try $try: $have of $want bytes"
done
(( have == want )) || { echo "FAILED chunk $i: $have/$want"; exit 1; }
dd if=$P of=$D/hash.k2d bs=8M oflag=seek_bytes seek=$s conv=notrunc status=none
rm -f $P
echo "$s $e $want" > $D/chunks/$i.done
echo "[$(date '+%F %T')] chunk $i done ($want bytes)"
