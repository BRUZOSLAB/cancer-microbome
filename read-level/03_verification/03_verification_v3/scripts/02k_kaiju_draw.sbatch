#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 02k_kaiju_draw.sbatch
# Purpose: Kaiju-only units: Kraken 2 calls on Kaiju's reads and the BLAST
#          draw.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && sbatch read-level/03_verification/03_verification_v3/scripts/02k_kaiju_draw.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# =============================================================================
# 02k_kaiju_draw.sbatch — Kaiju-only units: Kraken2 calls on Kaiju's reads + BLAST draw
# -----------------------------------------------------------------------------
# One array task per sample (line N of LIST: the samples with >= 1 row in
# units/kaiju_only_units.tsv).
#   1. Kraken2 standard-16, confidence 0.05, the pipeline's flags, with --output,
#      exactly as 02_kraken.sbatch. The report must be byte-identical to
#      results/05_kraken2, or the task FAILS and leaves the diff.
#   2. All classified per-read calls are kept (<S>.k2calls.tsv.gz): Kaiju-only units
#      need Kraken2's verdict on reads outside any Kraken2 unit clade.
#   3. 02k_kaiju_draw.py: each unit's Kaiju reads (gate: per-read == unit count),
#      Kraken2's call on each, and the seeded draw of <= 20 reads per unit.
#   4. Mate 1 of the drawn reads -> <S>.blastq.fa. <S>.kdraw.done written last;
#      a task with a .done file is skipped.
# Output: $A/verification_v3/kaiju_draw/<S>.{k2calls.tsv.gz,kk2reads.tsv.gz,kdcheck.tsv,
#         blastq.map.tsv,blastq.ids,blastq.fa,report_check,log,kdraw.done}
# USE: sbatch -w slurm-406 --array=1-N%4 --export=ALL,LIST=<file> 02k_kaiju_draw.sbatch
# =============================================================================
#SBATCH --job-name=v3k_draw
#SBATCH --partition=slurm
#SBATCH --chdir=/tmp
#SBATCH --cpus-per-task=4
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/verification_v3/logs/kdraw_%A_%a.out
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
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV="${CONDA_ENV:-cancer}"
export PATH=${CONDA_BASE}/envs/${CONDA_ENV}/bin:$PATH
A=${A_ROOT:-${COCKLE_ROOT}}
V=$A/verification_v3
DB=$A/kraken2_db/standard_16gb_20250402
T=${SLURM_CPUS_PER_TASK:-4}
: "${LIST:?LIST=sample list}"
S=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
[[ -n "$S" ]] || { echo "no sample at line $SLURM_ARRAY_TASK_ID of $LIST" >&2; exit 1; }
K=$V/kaiju_draw; mkdir -p "$K"
if [[ -s $K/$S.kdraw.done ]]; then echo "$S already done"; exit 0; fi
W=$V/tmp/kd_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; rm -rf "$W"; mkdir -p "$W"; trap 'rm -rf "$W"' EXIT
export TMPDIR=$W
echo "[$(date '+%F %T')] $S on $(hostname -s)"
r1=$A/results/04_refined/$S.refined_1.fastq.gz; r2=$A/results/04_refined/$S.refined_2.fastq.gz
old=$A/results/05_kraken2/$S.kraken2.report
for f in "$r1" "$r2" "$old" "$DB/hash.k2d" "$V/kaiju/$S.kaiju.C.tsv.gz" "$V/units/kaiju_only_units.tsv"; do
  [[ -s $f ]] || { echo "input missing: $f" >&2; exit 1; }
done

# 1. Kraken2 with per-read output (flags as results, plus --output)
kraken2 --db "$DB" --memory-mapping --threads "$T" --confidence 0.05 --paired --gzip-compressed \
        --report "$W/$S.report" --output "$W/out.k2" "$r1" "$r2" 2> "$W/$S.log"
if cmp -s "$W/$S.report" "$old"; then
  echo match > "$W/$S.report_check"
else
  echo MISMATCH > "$K/$S.report_check"
  diff "$old" "$W/$S.report" > "$K/$S.report.diff" || true
  echo "REPORT MISMATCH for $S: see $K/$S.report.diff" >&2
  exit 1
fi
rm -f "$K/$S.report.diff"

# 2. every classified call (read id, taxid)
awk -F'\t' '$1=="C"{print $2"\t"$3}' "$W/out.k2" > "$W/classified.tsv"
rm -f "$W/out.k2"
gzip -c "$W/classified.tsv" > "$W/$S.k2calls.tsv.gz"

# 3. unit reads, Kraken2's call on each, BLAST draw
python3 "$V/scripts/02k_kaiju_draw.py" "$S" "$V/kaiju/$S.kaiju.C.tsv.gz" "$W/classified.tsv" "$W" 20

# 4. mate 1 of the drawn reads; every drawn id must be found exactly once
seqkit grep -j 2 -f "$W/$S.blastq.ids" "$r1" -o "$W/q.fq"
seqkit fq2fa "$W/q.fq" -o "$W/$S.blastq.fa"
want=$(wc -l < "$W/$S.blastq.ids"); got=$(grep -c '^>' "$W/$S.blastq.fa" || true)
[[ "$want" == "$got" ]] || { echo "drawn $want reads, fetched $got from mate 1" >&2; exit 1; }

for x in k2calls.tsv.gz kk2reads.tsv.gz kdcheck.tsv blastq.map.tsv blastq.ids blastq.fa report_check log; do
  mv "$W/$S.$x" "$K/"
done
printf '%s\t%s\t%s\t%s\n' "$S" "$(hostname -s)" "$(date '+%F %T')" "$got" > "$K/$S.kdraw.done"
echo "[$(date '+%F %T')] DONE $S ($got BLAST queries)"
