#!/bin/bash
# ------------------------------------------------------------------------------
# 03_bracken_variants.sh
# Purpose: Run Bracken on confidence 0, 0.1, and 0 with reads assigned directly
#          to root, cellular organisms and Bacteria removed, to see how much
#          redistribution contributes.
# Inputs:  atlas_validation/kraken2/<sample>.conf*.report.
# Outputs: atlas_validation/bracken/.
# Run:     source read-level/config/paths.env && bash <deployed>/03_bracken_variants.sh <samples>
# ------------------------------------------------------------------------------
# Bracken (-r 150 -l S/G -t 10, as the pipeline) on: conf0, conf0.1, and conf0 with reads directly at
# root(1)/cellular organisms(131567)/Bacteria(2) removed (tests how much comes from redistribution of high-level reads)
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
A=${COCKLE_ROOT}; V=$A/atlas_validation; B=${CONDA_BASE}/envs/${CONDA_ENV}/bin
DB=$A/kraken2_db/standard_16gb_20250402
mkdir -p $V/bracken
for s in "$@"; do
  awk -F'\t' 'BEGIN{OFS="\t"} {t=$5; if(t==1||t==131567||t==2){$3=0} print}' $V/kraken2/$s.conf0.report > $V/bracken/$s.conf0_noHigh.report
  for v in conf0 conf0.1; do cp $V/kraken2/$s.$v.report $V/bracken/$s.$v.report; done
  for v in conf0 conf0.1 conf0_noHigh; do
    for L in S G; do
      PATH=$B:$PATH $B/bracken -d $DB -i $V/bracken/$s.$v.report -o $V/bracken/$s.$v.bracken.$L.tsv -r 150 -l $L -t 10 > $V/bracken/$s.$v.bracken.$L.log 2>&1 || echo "bracken failed $s $v $L"
    done
  done
done
