#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# release_kaiju_after_blast.sh
# Purpose: Release held Kaiju jobs on a node once its BLAST cache job has
#          ended.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && bash read-level/03_verification/03_verification_v3/scripts/release_kaiju_after_blast.sh
# Note:    Deploy first: rsync -a <this folder>/scripts/ "$COCKLE_ROOT/verification_v3/scripts/" (scripts call each other there).
# ------------------------------------------------------------------------------
# Kaiju (240G) cannot share slurm-103/104 with the nt cache job (760G) + BLAST;
# the Kaiju jobs there are held until the node's BLAST launcher has released
# its cache job, then released. Args: "cache_jobid:kaiju_jobid,kaiju_jobid" ...
busy() { local o; o=$(squeue -h -j "$1" -o %i 2>/dev/null) || o=err; [[ -n "$o" ]]; }
for spec in "$@"; do
  ( c=${spec%%:*}; ks=${spec#*:}
    while busy "$c"; do sleep 60; done
    scontrol release ${ks//,/ } && echo "[$(date '+%F %T')] cache $c ended, released $ks" ) &
done
wait
