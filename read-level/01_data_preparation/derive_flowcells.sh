#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# derive_flowcells.sh
# Purpose: Helper for 02_derive_flowcells.sbatch: tabulate flowcell and lane
#          from Illumina read names, per sample.
# Inputs:  --data DIR (project root with fastq/, fastq_from_bam/, manifests/).
# Outputs: TSV on stdout: sample_code, source, flowcell, lane, reads,
#          frac_of_sampled.
# Run:     bash read-level/01_data_preparation/derive_flowcells.sh --data "$COCKLE_ROOT" --nreads 200000 > flowcell_map.tsv
# ------------------------------------------------------------------------------
# =============================================================================
# derive_flowcells.sh — recover flowcell/lane per sample from read headers
# -----------------------------------------------------------------------------
# WHY
#   manifests/ena_metadata.tsv writes flowcell_id and lane_id as NA: ENA's
#   run-level metadata does not carry them (build_ena_metadata.py, "nowhere yet").
#   Every batch-aware analysis needs them — which pairs are same-flowcell, which
#   flowcells carry both disease classes, and whether a cohort-wide contrast is
#   confounded by run. They are recoverable: the Illumina read name encodes
#   instrument:run:FLOWCELL:LANE:tile:x:y.
#
# TWO HEADER SHAPES (both handled; the colon indices land the same either way)
#   ENA FASTQ route : @ERR10671768.1 A00627:49:HY5YMDSXX:3:2346:5575:7169/1
#   BAM route       : @A00627:36:HJGWCDSXX:3:2562:10529:30561
#   -> field 2 when present and colon-bearing, else field 1; then a[3]=flowcell,
#      a[4]=lane (the leading '@' rides on a[1] and shifts nothing).
#
# SAMPLING
#   Reads the first --nreads records, not the whole file. Both routes derive from
#   COORDINATE-SORTED BAMs, so file order tracks genome position, not flowcell —
#   the head is a fair sample of flowcell composition, not a run-order artefact.
#   Still a sample: a flowcell contributing a tiny fraction can be missed, so the
#   read count behind every fraction is reported and callers can raise --nreads.
#
# USE   bin/derive_flowcells.sh [--nreads N] [--jobs J] > flowcell_map.tsv
# OUT   sample_code  source  flowcell  lane  reads  frac_of_sampled
# =============================================================================
set -euo pipefail

NREADS=400000
JOBS=12
DATA_DEFAULT="${COCKLE_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}"
DATA="${DATA:-$DATA_DEFAULT}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --nreads) NREADS="$2"; shift 2 ;;
        --jobs)   JOBS="$2";   shift 2 ;;
        --data)   DATA="$2";   shift 2 ;;
        *) echo "unknown arg: $1" >&2; exit 2 ;;
    esac
done

FASTQ_DIR="$DATA/fastq"
BAM_DIR="$DATA/fastq_from_bam"
MAP="$DATA/manifests/sample_name_map.csv"
BAMMAP="$DATA/manifests/skipped_bam_only.tsv"

[[ -f "$MAP"    ]] || { echo "missing $MAP" >&2; exit 1; }
[[ -f "$BAMMAP" ]] || { echo "missing $BAMMAP" >&2; exit 1; }

scan_one() {
    local code="$1" src="$2" path="$3" nreads="$4"
    [[ -s "$path" ]] || { echo "MISSING	$code	$src	$path" >&2; return 0; }
    # head -N on the decompressed stream; SIGPIPE to pigz is expected and fine.
    pigz -dc -p 2 "$path" 2>/dev/null | head -n $(( nreads * 4 )) \
      | awk -v code="$code" -v src="$src" '
          NR%4==1 {
              h = (NF>=2 && $2 ~ /:/) ? $2 : $1
              split(h, a, ":")
              if (a[3] != "" && a[4] != "") { key = a[3] "\t" a[4]; n[key]++; tot++ }
          }
          END {
              if (tot == 0) { printf "%s\t%s\tNA\tNA\t0\t0\n", code, src; exit }
              for (k in n) printf "%s\t%s\t%s\t%d\t%.6f\n", code, src, k, n[k], n[k]/tot
          }'
}
export -f scan_one

{
    # FASTQ route: keyed by accession on disk, reported by sample code
    tail -n +2 "$MAP" | awk -F, '!seen[$1]++ {print $2"\tFASTQ\t"$1}'
    # BAM route: files are already named by sample code
    tail -n +2 "$BAMMAP" | awk -F'\t' 'NF>=2 {print $2"\tBAM\t"$1}'
} | while IFS=$'\t' read -r code src acc; do
        if [[ "$src" == "FASTQ" ]]; then
            printf '%s\t%s\t%s\n' "$code" "$src" "$FASTQ_DIR/${acc}_1.fastq.gz"
        else
            printf '%s\t%s\t%s\n' "$code" "$src" "$BAM_DIR/${code}_1.fastq.gz"
        fi
  done \
  | xargs -P "$JOBS" -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r c s p <<< "$1"; scan_one "$c" "$s" "$p" '"$NREADS" _ {}
