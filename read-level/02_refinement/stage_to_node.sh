#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# stage_to_node.sh
# Purpose: Copy one shard of 04_dedup reads, the Kraken 2 database and
#          keep_nonhost.sh to a compute node's local scratch.
# Inputs:  Node name; $COCKLE_ROOT/results/provenance/lists/shard_<node>.txt.
# Outputs: /mnt/<node>/ahakimzadeh/cockle_refine/ on that node.
# Run:     source read-level/config/paths.env && bash read-level/02_refinement/stage_to_node.sh <node>
# ------------------------------------------------------------------------------
# stage_to_node.sh <node> — copy one shard's inputs from the archive (slurm-406)
# to <node>:/scratch/ahakimzadeh/cockle_refine, via this dispatch node's /mnt mounts.
# Integrity is checked on the node itself (gzip -t per input inside 02_refine),
# because NFS writes can produce right-size, wrong-content files (trap 2).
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
N=${1:?node}
A=${COCKLE_ROOT}
D=/mnt/$N/ahakimzadeh/cockle_refine
LIST=$A/results/provenance/lists/shard_$N.txt
mkdir -p "$D/in/04_dedup" "$D/bin" "$D/ref" "$D/lists" "$D/logs"
cp "$LIST" "$D/lists/shard.txt"
cp "${CAMI_DIR:-$A/cockle-microbiome}/bin/keep_nonhost.sh" "$D/bin/"
rsync -a "$A/kraken2_db/" "$D/kraken2_db/"
sed 's/$/.nonhost_1.fastq.gz/' "$LIST" > "$D/lists/files.txt"
sed 's/$/.nonhost_2.fastq.gz/' "$LIST" >> "$D/lists/files.txt"
rsync -a --files-from="$D/lists/files.txt" "$A/results/04_dedup/" "$D/in/04_dedup/"
echo "$N staged: $(ls "$D/in/04_dedup" | wc -l) read files, $(du -sh "$D" | cut -f1)"
