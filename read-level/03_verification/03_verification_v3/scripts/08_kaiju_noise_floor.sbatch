#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 08_kaiju_noise_floor.sbatch
# Purpose: Kaiju's false-positive floor on pure cockle DNA (escaped reads,
#          simulated reads, assembly fragments).
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/08_kaiju_noise_floor.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 08_kaiju_noise_floor.sbatch — Kaiju's false-positive floor on pure cockle DNA
# -----------------------------------------------------------------------------
# Kraken2's floor was measured (verification_v2/noise, calibration/
# false_positive_floor); Kaiju's never was. Every microbial call on these sets is
# false by construction:
#   escaped  2.2 M real cockle read pairs that escaped the V1.2 host screen
#            (removed by host_v2)            verification_v2/noise/escaped_{1,2}.fq.gz
#   sim      2 M pairs simulated from host_v2 with 1% SNPs   verification_v2/noise/sim_{1,2}.fq.gz
#   frags    2 M fragments of the cockle assembly (single)   calibration/false_positive_floor/frags.fa.gz
# Kaiju exactly as the pipeline ran it (nr_euk, 2023 nodes.dmp, kaiju defaults:
# greedy, -e 3, -m 11, -s 65, SEG on), one index load (kaiju-multi).
# Output: verification_v3/noise_kaiju/<set>.kaiju.C.tsv.gz (read, taxid), <set>.counts.tsv
# =============================================================================
#SBATCH --job-name=v3_kjnoise
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=16
#SBATCH --mem=240G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/verification_v3/logs/kjnoise_%j.out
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
O=$A/verification_v3/noise_kaiju; mkdir -p "$O"
W=$A/verification_v3/tmp/kjnoise_$SLURM_JOB_ID; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
N=$A/verification_v2/noise
# kaiju-multi needs paired lists of equal length: frags run as single-end separately
kaiju-multi -t ${DB_DIR}/Kaiju/nodes.dmp -f ${DB_DIR}/Kaiju/kaiju_db_nr_euk.fmi -z "$SLURM_CPUS_PER_TASK" \
  -i "$N/escaped_1.fq.gz,$N/sim_1.fq.gz" -j "$N/escaped_2.fq.gz,$N/sim_2.fq.gz" \
  -o "$W/escaped.out,$W/sim.out" 2> "$W/multi.log"
kaiju -t ${DB_DIR}/Kaiju/nodes.dmp -f ${DB_DIR}/Kaiju/kaiju_db_nr_euk.fmi -z "$SLURM_CPUS_PER_TASK" \
  -i "$A/calibration/false_positive_floor/frags.fa.gz" -o "$W/frags.out" 2> "$W/frags.log"
for s in escaped sim frags; do
  awk -F'\t' -v s="$s" -v cf="$O/$s.counts.tsv" 'BEGIN{OFS="\t"} {n++} $1=="C"{c++; print $2, $3}
      END{printf "set\tpairs\tclassified\n%s\t%d\t%d\n", s, n, c > cf}' "$W/$s.out" | gzip -c > "$O/$s.kaiju.C.tsv.gz"
done
cp "$W/multi.log" "$W/frags.log" "$O/"
echo "[$(date '+%F %T')] DONE"
