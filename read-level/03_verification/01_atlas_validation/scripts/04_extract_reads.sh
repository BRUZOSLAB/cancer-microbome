#!/bin/bash
# ------------------------------------------------------------------------------
# 04_extract_reads.sh
# Purpose: Earlier version of 04_extract_reads.py that matched only the species
#          taxid.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/01_atlas_validation/scripts/04_extract_reads.sh
# Note:    Superseded by 04_extract_reads.py; kept as the record.
# ------------------------------------------------------------------------------
# Extract read IDs by Kraken2 (conf 0) assignment and pull mate-1 sequences for BLAST.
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
mkdir -p $V/blast/ids
for s in DNCE17_3646F EICE18_872F ECCE18_75M; do
  # col3 of kraken output is "name (taxid N)" only with --use-names; here it's plain taxid
  zcat $V/kraken2/$s.conf0.out.gz | awk -F'\t' -v s=$s -v o=$V/blast/ids '
    $3==456327 {print $2 > o"/"s".XE.ids"}
    $3==338    {print $2 > o"/"s".Xgenus.ids"}
    $3==78331||$3==77643 {print $2 > o"/"s".MC.ids"}
    $3==1||$3==131567||$3==2 {print $2 > o"/"s".HIGH.all.ids"}'
  shuf --random-source=<(yes) -n 40 $V/blast/ids/$s.HIGH.all.ids > $V/blast/ids/$s.HIGH.ids
  # conf0.1 assignment of the same reads
  zcat $V/kraken2/$s.conf0.1.out.gz | awk -F'\t' '{print $2"\t"$3}' > $V/blast/ids/$s.conf0.1.assign.tmp
  for c in XE Xgenus MC HIGH; do
    [ -s $V/blast/ids/$s.$c.ids ] || continue
    $B/seqkit grep -f $V/blast/ids/$s.$c.ids $A/results/04_dedup/$s.nonhost_1.fastq.gz \
      | $B/seqkit fq2fa | sed "s/^>\(\S*\).*/>${s}|${c}|\1/" > $V/blast/$s.$c.fa
  done
done
cat $V/blast/*.fa > $V/blast/query_all.fa
grep -c ">" $V/blast/*.fa
