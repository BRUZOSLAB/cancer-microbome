#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 04c_readlevel_staged.sh
# Purpose: run 04b_readlevel.sbatch for every task on another slurm node while
#          slurm-406 is fully allocated. The inputs (Kraken2 reports, per-read
#          calls, refined FASTQ of the 48 task samples, references, scripts,
#          tasks.tsv) are streamed from the login node's /mnt/slurm-406 view
#          into node-local /scratch through srun's stdin, in the same relative
#          layout; 04b runs per task with A_ROOT pointing at the mirror;
#          readlevel/ (alignment tables, ids, mate FASTA) is streamed back. The
#          mirror is deleted afterwards. Partition: slurm only.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/C_contam_misassign" && bash scripts/04c_readlevel_staged.sh
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/C_contam_misassign/scripts/04c_readlevel_staged.sh
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# 04c_readlevel_staged.sh NODE - run 04b_readlevel.sbatch for every task on another slurm
# node while slurm-406 is fully allocated. The inputs (Kraken2 reports, per-read calls,
# refined FASTQ of the 48 task samples, references, scripts, tasks.tsv) are streamed from
# the login node's /mnt/slurm-406 view into node-local /scratch through srun's stdin, in the
# same relative layout; 04b runs per task with A_ROOT pointing at the mirror; readlevel/
# (alignment tables, ids, mate FASTA) is streamed back. The mirror is deleted afterwards.
# Partition: slurm only. Tasks already done here are skipped by 04b.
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
SCRATCH_DIR="${SCRATCH_DIR:-/scratch/ahakimzadeh}"
NODE=${1:-slurm-103}
ROOT=${COCKLE_ROOT}
C=analysis_20261016/C_contam_misassign
cd "$ROOT"
list=$(mktemp); trap 'rm -f $list' EXIT
echo "$C/scripts" "$C/refs" "$C/work/tasks.tsv" | tr ' ' '\n' > "$list"
[[ -d $C/readlevel ]] && echo "$C/readlevel" >> "$list"
for s in $(tail -n +2 "$C/work/tasks.tsv" | cut -f3 | sort -u); do
  printf "%s\n" results/05_kraken2/$s.kraken2.report verification_v3/kaiju_draw/$s.k2calls.tsv.gz \
         results/04_refined/$s.refined_1.fastq.gz results/04_refined/$s.refined_2.fastq.gz >> "$list"
done
n=$(tail -n +2 "$C/work/tasks.tsv" | wc -l)
tar cf - -T "$list" \
 | srun -p slurm -w "$NODE" -c 8 --mem=16G -t 04:00:00 -J c_rl_stage --chdir=/tmp bash -c "
    set -e; M=\$(mktemp -d ${SCRATCH_DIR}/c_stage_XXXXXX); trap 'rm -rf \$M' EXIT; cd \$M; tar xf - 1>&2
    for i in \$(seq 1 $n); do
      SLURM_ARRAY_TASK_ID=\$i SLURM_CPUS_PER_TASK=8 A_ROOT=\$M TMPROOT=\$M bash $C/scripts/04b_readlevel.sbatch 1>&2 || echo \"task \$i failed\" 1>&2
    done
    cd \$M/$C; tar cf - readlevel" \
 | tar xf - -C "$ROOT/$C"
