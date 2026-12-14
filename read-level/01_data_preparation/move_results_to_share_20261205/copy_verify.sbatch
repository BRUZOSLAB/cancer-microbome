#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# copy_verify.sbatch
# Purpose: Copy results/ to group storage with the share numbering (06xx_*),
#          then verify every file by md5 read back with O_DIRECT.
# Inputs:  $COCKLE_ROOT/results.
# Outputs: $SHARE_RESULTS_DIR (copy and README.md); source.md5, verify.txt,
#          rename_map.tsv in the log folder.
# Run:     source read-level/config/paths.env && sbatch read-level/01_data_preparation/move_results_to_share_20261205/copy_verify.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Nothing is deleted here; the local copy was removed separately after ALL VERIFIED.
# ------------------------------------------------------------------------------
#SBATCH --job-name=mv_results
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/logs/move_results_to_share_20261205/copy_verify_%j.out
#SBATCH --chdir=/tmp
# Copy Alicia_nature_data/results to the group share with the share's numbering, then verify every file
# by md5 read back from the share with O_DIRECT. Nothing is deleted here; deletion is a separate step.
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
SHARE_RESULTS_DIR="${SHARE_RESULTS_DIR:-/marine-cancers/06_BIOINFORMATICS_ANALYSIS/0600_analysis_read_level_microbiome}"
SRC=${COCKLE_ROOT}/results
DST=${SHARE_RESULTS_DIR}
L=${COCKLE_ROOT}/logs/move_results_to_share_20261205
cd $L
cat > rename_map.tsv <<'MAP'
01_trimmed	0601_trimmed
02_host_removed	0602_host_removed
03_human_removed	0603_human_removed
04_dedup	0604_dedup
04_refined	0605_refined
05_kraken2	0606_kraken2
06_bracken	0607_bracken
07_kaiju	0608_kaiju
08_summary	0609_summary
09_tables	0610_tables
10_pairs	0611_pairs
11_paired_test	0612_paired_test
pipeline_info	0613_pipeline_info/pipeline_info
pipeline_info_bamfetch	0613_pipeline_info/pipeline_info_bamfetch
pipeline_info_stats	0613_pipeline_info/pipeline_info_stats
provenance	0614_provenance
MAP
# every top-level entry must be mapped (README.md handled separately)
unm=$(ls -A $SRC | grep -vxF -f <(cut -f1 rename_map.tsv) | grep -vx README.md || true)
[[ -z $unm ]] || { echo "UNMAPPED entries: $unm"; exit 1; }
echo "$(date '+%F %T') phase 1: source md5"
: > source.md5
while IFS=$'\t' read -r old new; do
  (cd $SRC/$old && find . -type f -print0 | sort -z | xargs -0 -P 8 -n 50 md5sum) | sed "s|  \./|  $new/|" >> source.md5
done < rename_map.tsv
find $SRC -mindepth 1 -type f | wc -l > source_filecount.txt
echo "files: $(wc -l < source.md5) (find: $(cat source_filecount.txt) incl. README.md)"
echo "$(date '+%F %T') phase 2: copy"
mkdir -p $DST/0613_pipeline_info
while IFS=$'\t' read -r old new; do
  rsync -rt --chmod=Du=rwx,Dg=rwx,Do=rx,Fu=rw,Fg=rw,Fo=r $SRC/$old/ $DST/$new/
done < rename_map.tsv
{ cat $SRC/README.md; printf '\n## Moved to the group share (2026-12-05)\n\nCopied from slurm-406 `/scratch/ahakimzadeh/Alicia_nature_data/results/` and renamed to the share numbering. Every file was md5-verified on the share (read back with O_DIRECT) before the slurm-406 copy was removed. Paths above use the old names; the map is:\n\n| old | new |\n|---|---|\n'; awk -F'\t' '{print "| `"$1"` | `"$2"` |"}' rename_map.tsv; printf '\nThe scripts and logs referred to above (`../logs`, `cockle-microbiome/`, `bin/`) stayed on slurm-406 in `Alicia_nature_data/`.\n'; } > $DST/README.md
chmod 664 $DST/README.md
echo "$(date '+%F %T') phase 3: verify from share (O_DIRECT)"
export DST
check() { f=$1; e=$2; g=$(dd if="$DST/$f" bs=16M iflag=direct status=none | md5sum | cut -d' ' -f1); [[ $g == $e ]] && echo "OK  $f" || echo "BAD $f $g != $e"; }
export -f check
awk '{h=$1; $1=""; sub(/^ +/,""); print $0"\t"h}' source.md5 | tr '\n' '\0' | xargs -0 -P 8 -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r f e <<< "{}"; check "$f" "$e"' > verify.txt
ok=$(grep -c '^OK ' verify.txt || true); bad=$(grep -c '^BAD ' verify.txt || true); n=$(wc -l < source.md5)
dstn=$(find $DST -type f ! -name README.md | wc -l)
echo "$(date '+%F %T') verify: OK $ok, BAD $bad, expected $n, files on share (excl. README) $dstn"
[[ $ok == $n && $bad == 0 && $dstn == $n ]] && echo "ALL VERIFIED" || { echo "NOT VERIFIED"; exit 1; }
