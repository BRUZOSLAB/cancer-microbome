#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 00_taxdump.sh
# Purpose: Download one NCBI taxdump used to compare the taxids of all three
#          legs.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/03_verification_v3/scripts/00_taxdump.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 00_taxdump.sh — one fresh NCBI taxonomy for all three legs
# -----------------------------------------------------------------------------
# Kraken2 (standard-16, 2025-04), Kaiju (nr_euk, 2023) and BLAST nt (2025-04)
# each carry their own taxonomy snapshot. Their taxids are resolved to genus and
# species through ONE taxdump (merged.dmp maps retired ids to current ones), so
# the three legs are compared by taxid lineage, never by free-text names.
#
# Runs on the LOGIN node (compute nodes have no internet). Idempotent: an
# existing, md5-verified snapshot is left alone.
# Output: verification_v3/taxonomy/taxdump_<YYYYMMDD>/{nodes,names,merged,delnodes}.dmp
#         verification_v3/taxonomy/CURRENT  (name of the snapshot all scripts use)
# USE: bash 00_taxdump.sh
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
T=$A/verification_v3/taxonomy
if [[ -s $T/CURRENT && -s $T/$(cat "$T/CURRENT")/nodes.dmp ]]; then
  echo "taxonomy present: $T/$(cat "$T/CURRENT")"; exit 0
fi
D=$T/taxdump_$(date +%Y%m%d)
mkdir -p "$D"
cd "$D"
URL=https://ftp.ncbi.nlm.nih.gov/pub/taxonomy
curl -fsS --retry 3 -o taxdump.tar.gz "$URL/taxdump.tar.gz"
curl -fsS --retry 3 -o taxdump.tar.gz.md5 "$URL/taxdump.tar.gz.md5"
md5sum -c taxdump.tar.gz.md5
tar -xzf taxdump.tar.gz nodes.dmp names.dmp merged.dmp delnodes.dmp
md5sum nodes.dmp names.dmp merged.dmp delnodes.dmp taxdump.tar.gz > MD5SUMS
date -u '+downloaded %FT%TZ from '"$URL" > SOURCE
basename "$D" > "$T/CURRENT"
echo "taxonomy: $D ($(wc -l < nodes.dmp) nodes, $(wc -l < merged.dmp) merged)"
