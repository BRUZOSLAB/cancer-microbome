#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 06b_remote_inner.sh
# Purpose: executed on the remote node inside the staged mirror (cwd = mirror
#          root): runs 06b_msa.sbatch with C pointed at the mirror; prints the
#          tblastn outputs as tar.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && bash scripts/06b_remote_inner.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/06b_remote_inner.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 06b_remote_inner.sh - executed on the remote node inside the staged mirror (cwd = mirror
# root): runs 06b_msa.sbatch with C pointed at the mirror; prints the tblastn outputs as tar.
set -euo pipefail
# Paths: from read-level/config/paths.env (source it before running; sbatch
# passes the environment on). The defaults are the original locations.
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
M=$PWD
C=analysis_20261016/C_contam_misassign
sed -e "s|^C=.*|C=$M/$C|" -e "s|mktemp -d \${SCRATCH_DIR}/|mktemp -d $M/|" "$C/scripts/06b_msa.sbatch" > "$M/msa_run.sh"
bash "$M/msa_run.sh" 1>&2
cd "$C"
tar cf - readlevel/*/*/msa_tblastn.*
