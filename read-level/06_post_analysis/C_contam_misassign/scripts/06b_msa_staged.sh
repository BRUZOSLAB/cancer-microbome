#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 06b_msa_staged.sh
# Purpose: run 06b_msa.sbatch on a slurm node other than slurm-406 (full):
#          streams the Renibacterium read sets (+ one Leclercia negative
#          control) and the msa queries in, runs tblastn in a node-local
#          mirror, streams msa_tblastn.* back.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && bash scripts/06b_msa_staged.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/06b_msa_staged.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 06b_msa_staged.sh - run 06b_msa.sbatch on a slurm node other than slurm-406 (full):
# streams the Renibacterium read sets (+ one Leclercia negative control) and the msa
# queries in, runs tblastn in a node-local mirror, streams msa_tblastn.* back.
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
ROOT=${COCKLE_ROOT}
C=analysis_20261016/C_contam_misassign
cd "$ROOT"
tar cf - --exclude='*.aln.tsv.gz' "$C/scripts" "$C/refs/msa_test" "$C/readlevel/Renibacterium" "$C/readlevel/Leclercia/DNCE17_3657F" \
 | srun -p slurm -x slurm-406 -c 4 --mem=4G -t 00:30:00 -J c_msa --chdir=/tmp \
     bash -c 'd=$(mktemp -d /tmp/ahakimzadeh_msa_XXXXXX) && cd "$d" && tar xf - && bash analysis_20261016/C_contam_misassign/scripts/06b_remote_inner.sh' \
 | tar xf - -C "$ROOT/$C"
