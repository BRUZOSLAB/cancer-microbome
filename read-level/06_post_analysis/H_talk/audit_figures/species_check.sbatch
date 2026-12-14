#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# species_check.sbatch
# Purpose: which organisms are behind the reagent-list genera? Kraken2-assigned
#          reads of the strongest native foot sample per country, aligned to
#          every GTDB r226 species representative of the genus.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && sbatch audit_figures/species_check.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/audit_figures/species_check.sbatch
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
# species_check.sbatch - which organisms are behind the reagent-list genera? Kraken2-assigned reads of the
# strongest native foot sample per country, aligned to every GTDB r226 species representative of the genus.
#SBATCH --job-name=h_species
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=4
#SBATCH --mem=30G
#SBATCH --time=03:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/audit_figures
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/analysis_20261016/H_talk/audit_figures/species_check_%j.log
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
export LC_ALL=C
A=${COCKLE_ROOT}
C=$A/analysis_20261016/C_contam_misassign
O=$PWD/species; W=$O/work; mkdir -p "$W"
T=${SLURM_CPUS_PER_TASK:-4}
python species_pick.py > "$O/picks.tsv"
cat "$O/picks.tsv"
: > "$O/names.tsv"
while IFS=$'\t' read -r name tid samples countries kr; do
  python - "$name" "$C/mags/gtdb_subset_taxonomy.tsv" "$C/mags/gtdb_subset_paths.txt" "$W/$name.paths" >> "$O/names.tsv" <<'E'
import re, sys
n, tax, paths, out = sys.argv[1:]
want = {}
for l in open(tax):
    a, t = l.rstrip("\n").split("\t")
    if re.search(rf";g__{n}(_[A-Z]+)?;", t):
        want[a.split("_", 1)[1]] = t.split(";s__")[1]
with open(out, "w") as fh:
    for l in open(paths):
        l = l.strip()
        m = re.search(r"(GC[AF]_\d+\.\d+)_genomic", l)
        if m and m.group(1) in want:
            fh.write(f"{m.group(1)}\t{l}\n")
            print(f"{m.group(1)}\t{want[m.group(1)]}")
E
  fa=$W/$name.fa; : > "$fa"
  while IFS=$'\t' read -r acc p; do zcat "$p" | sed "s/^>/>$acc|/" >> "$fa"; done < "$W/$name.paths"
  echo "$name: $(wc -l < "$W/$name.paths") representatives, $(grep -c '>' "$fa") contigs"
  minimap2 -x sr -t "$T" -d "$W/$name.mmi" "$fa" 2>/dev/null
  for S in ${samples//,/ }; do
    r1=$A/results/04_refined/$S.refined_1.fastq.gz; r2=$A/results/04_refined/$S.refined_2.fastq.gz
    python3 -I "$C/scripts/clade_reads.py" "$A/results/05_kraken2/$S.kraken2.report" "$A/verification_v3/kaiju_draw/$S.k2calls.tsv.gz" "$tid" "$W/$S.ids" 200000 "$S" > /dev/null
    seqkit grep -j 2 -f "$W/$S.ids" "$r1" > "$W/q1.fq"; seqkit grep -j 2 -f "$W/$S.ids" "$r2" > "$W/q2.fq"
    echo "$(( $(wc -l < "$W/q1.fq") / 2 ))" > "$O/${name}__$S.n"
    cat "$W/q1.fq" <(sed '1~4s/^@\([^ ]*\).*/@\1_2/' "$W/q2.fq") > "$W/q.fq"
    minimap2 -c -x sr --secondary=no -t "$T" "$W/$name.mmi" "$W/q.fq" 2>/dev/null > "$O/${name}__$S.paf"
    rm -f "${W:?}/q1.fq" "${W:?}/q2.fq" "${W:?}/q.fq"
  done
  rm -f "${W:?}/${name:?}.fa" "${W:?}/${name:?}.mmi"
done < "$O/picks.tsv"
python species_summary.py "$O" "$O/names.tsv"
echo finished
