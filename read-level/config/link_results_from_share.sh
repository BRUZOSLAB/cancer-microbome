#!/usr/bin/env bash
# Rebuild the original results/ layout as symlinks into group storage.
#
# On 2026-12-05 the CaMi results were moved from $COCKLE_ROOT/results to
# $SHARE_RESULTS_DIR and renumbered in pipeline order (06xx_*). The scripts in this
# repository still use the original names (results/05_kraken2, results/09_tables, ...).
# This script creates a folder of symlinks with the original names, so the scripts run
# unchanged against the share. Point RESULTS_DIR at it afterwards.
#
# Usage:
#     source read-level/config/paths.env
#     bash read-level/config/link_results_from_share.sh <target_dir>
#     export RESULTS_DIR=<target_dir>
#
# Run it on a compute node: the share is not mounted on the login node.

set -euo pipefail
source "$(dirname "$0")/paths.env"

target="${1:?usage: link_results_from_share.sh <target_dir>}"
src="${SHARE_RESULTS_DIR}"
[ -d "$src" ] || { echo "share not visible: $src (run on a compute node)" >&2; exit 1; }
mkdir -p "$target"

# original name -> name on the share
while read -r old new; do
    if [ -e "$src/$new" ]; then
        ln -sfn "$src/$new" "$target/$old"
    else
        echo "missing on share: $new (for $old)" >&2
    fi
done <<'MAP'
01_trimmed        0601_trimmed
02_host_removed   0602_host_removed
03_human_removed  0603_human_removed
04_dedup          0604_dedup
04_refined        0605_refined
05_kraken2        0606_kraken2
06_bracken        0607_bracken
07_kaiju          0608_kaiju
08_summary        0609_summary
09_tables         0610_tables
10_pairs          0611_pairs
11_paired_test    0612_paired_test
pipeline_info     0613_pipeline_info
provenance        0614_provenance
MAP

echo "linked into $target; now: export RESULTS_DIR=$target"
