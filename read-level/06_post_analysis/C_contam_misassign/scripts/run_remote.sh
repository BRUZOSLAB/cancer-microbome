#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# run_remote.sh
# Purpose: run a light Python step of this folder on a slurm node other than
#          slurm-406 (used while slurm-406 was fully allocated). Compute nodes
#          cannot see /mnt/slurm-406, so a mirror of the needed files (same
#          relative layout under ROOT: this fo
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && bash scripts/run_remote.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/run_remote.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# run_remote.sh PY_SCRIPT - run a light Python step of this folder on a slurm node other
# than slurm-406 (used while slurm-406 was fully allocated). Compute nodes cannot see
# /mnt/slurm-406, so a mirror of the needed files (same relative layout under ROOT:
# this folder's scripts/ tables/ refs/ work/ readlevel/ (without read FASTA), the two
# A_stats_depth tables and atlas/tables/atlas_genus.tsv) is streamed in through srun's
# stdin, the step runs in node-local scratch, and tables/, figures/ and
# atlas_genus_flagged.tsv are streamed back into this folder. Partition is always slurm.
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
ROOT=${COCKLE_ROOT}
C=analysis_20261016/C_contam_misassign
step=$1
cd "$ROOT"
extra=()
for f in analysis_20261016/A_stats_depth/T1_depth/named_movers.tsv \
         analysis_20261016/A_stats_depth/paired_all_tiers/paired_results_bracken_genus.tsv \
         atlas/tables/atlas_genus.tsv; do [[ -e $f ]] && extra+=("$f"); done
tar cf - --exclude='readlevel/*/*/q_*.fa' "$C/scripts" "$C/tables" "$C/refs" "$C/work" "$C/figures" \
    $( [[ -d $C/readlevel ]] && echo "$C/readlevel" ) "${extra[@]}" \
 | srun -p slurm -x slurm-406 -c 2 --mem=16G -t 01:00:00 -J c_remote --chdir=/tmp bash -c "
    set -e; W=\$(mktemp -d /tmp/ahakimzadeh_c_XXXXXX); trap 'rm -rf \$W' EXIT; cd \$W; tar xf - ;
    ${CONDA_BASE}/envs/${CONDA_ENV}/bin/python -B $C/scripts/$step 1>&2
    cd $C; tar cf - tables figures \$(ls atlas_genus_flagged.tsv 2>/dev/null)" \
 | tar xf - -C "$ROOT/$C"
