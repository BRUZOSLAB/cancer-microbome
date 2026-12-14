#!/usr/bin/env bash
# ------------------------------------------------------------------------------
# 01_build_host_v2.sbatch
# Purpose: Build host_v2, the second host reference: C. edule V1.2 plus
#          xbCerEdul1.1 primary and alternate haplotype. 5 kb windows
#          classified as microbial by Kraken 2 (confidence 0.5) are masked
#          before indexing.
# Inputs:  $COCKLE_ROOT/reference/cockle_V1.2.fa.gz,
#          reference/xbCerEdul1.1/*.fna.gz; Kraken 2 standard-16.
# Outputs: $COCKLE_ROOT/reference/host_v2/: host_v2.masked.fa.gz,
#          host_v2.sr.mmi, masked_windows.tsv, SUMMARY.txt (copies in
#          host_v2/).
# Run:     source read-level/config/paths.env && sbatch read-level/02_refinement/01_build_host_v2.sbatch
#          #SBATCH --chdir/--output below are the original locations;
#          override them on the sbatch command line.
# ------------------------------------------------------------------------------
# =============================================================================
# 01_build_host_v2.sbatch — second-pass host reference for the refine step
# -----------------------------------------------------------------------------
# Combines three C. edule assemblies (V1.2 used by the pipeline, plus the Darwin
# Tree of Life xbCerEdul1.1 primary and alternate haplotype, a different animal)
# so polymorphic host reads that miss V1.2 are still caught (project_log trap 37+).
#
# Before indexing, every assembly is checked for microbial sequence (trap 24):
# 5 kb windows are classified with Kraken2 at confidence 0.5, and windows
# assigned inside Bacteria, Archaea or Viruses are hard-masked with N. A
# contaminated host reference would silently delete real microbial reads.
#
# OUT: reference/host_v2/{host_v2.masked.fa.gz, host_v2.sr.mmi, masked_windows.tsv, SUMMARY.txt}
# =============================================================================
#SBATCH --job-name=cockle_hostv2
#SBATCH --partition=slurm
#SBATCH --nodelist=slurm-406
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=06:00:00
#SBATCH --chdir=/scratch/ahakimzadeh/Alicia_nature_data
#SBATCH --output=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/hostv2_%j.out
#SBATCH --error=/scratch/ahakimzadeh/Alicia_nature_data/slurm_logs/hostv2_%j.out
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
P=${COCKLE_ROOT}
DB=$P/kraken2_db/standard_16gb_20250402
OUT=$P/reference/host_v2
T=${SLURM_CPUS_PER_TASK:-16}
export TMPDIR=$P/tmp; mkdir -p "$TMPDIR" "$OUT"; cd "$OUT"

SRC=( "$P/reference/cockle_V1.2.fa.gz"
      "$P/reference/xbCerEdul1.1/GCA_963989375.1_xbCerEdul1.1_genomic.fna.gz"
      "$P/reference/xbCerEdul1.1/GCA_963989325.1_xbCerEdul1.1_alternate_haplotype_genomic.fna.gz" )
TAG=( v12 xbp xba )

echo "[$(date '+%F %T')] combine (prefix names so the three assemblies cannot collide)"
: > host_v2.fa
for i in 0 1 2; do
  [[ -s "${SRC[$i]}" ]] || { echo "missing ${SRC[$i]}" >&2; exit 1; }
  seqkit replace -p '^(\S+).*' -r "${TAG[$i]}|\$1" "${SRC[$i]}" >> host_v2.fa
done
seqkit stats -T host_v2.fa > host_v2.stats.tsv

echo "[$(date '+%F %T')] classify 5 kb windows"
seqkit sliding -g -s 5000 -W 5000 host_v2.fa -o windows.fa
kraken2 --db "$DB" --threads "$T" --memory-mapping --confidence 0.5 \
        --report windows.report --output windows.out windows.fa 2> windows.log

echo "[$(date '+%F %T')] pick windows inside Bacteria/Archaea/Viruses"
awk -F'\t' '$1=="C"{print $2"\t"$3}' windows.out > windows.classified.tsv
python3 - "$DB/nodes.dmp" "$DB/names.dmp" <<'EOF'
import sys
parent, name = {}, {}
for l in open(sys.argv[1]):
    f = l.split("\t|\t"); parent[f[0]] = f[1]
for l in open(sys.argv[2]):
    f = l.split("\t|\t")
    if f[3].startswith("scientific name"): name[f[0]] = f[1]
DOM = {"2": "Bacteria", "2157": "Archaea", "10239": "Viruses", "2759": "Eukaryota"}
def domain(t):
    seen = 0
    while t in parent and t != "1" and seen < 100:
        if t in DOM: return DOM[t]
        t = parent[t]; seen += 1
    return "other"
bed = open("masked_windows.tsv", "w")
bed.write("seq\tstart\tend\ttaxid\ttaxon\tdomain\n")
for l in open("windows.classified.tsv"):
    wid, tax = l.rstrip("\n").split("\t")
    d = domain(tax)
    if d in ("Bacteria", "Archaea", "Viruses"):
        seq, rng = wid.rsplit("_sliding:", 1)
        s, e = rng.split("-")
        bed.write(f"{seq}\t{int(s)-1}\t{e}\t{tax}\t{name.get(tax,'?')}\t{d}\n")
EOF
echo "windows total:      $(grep -c '>' windows.fa)"
echo "windows classified: $(wc -l < windows.classified.tsv)"
echo "windows masked:     $(($(wc -l < masked_windows.tsv)-1))"
tail -n +2 masked_windows.tsv | cut -f6 | sort | uniq -c
tail -n +2 masked_windows.tsv | cut -f5 | sort | uniq -c | sort -rn | head -20

echo "[$(date '+%F %T')] mask and index"
python3 - <<'EOF'
import collections
iv = collections.defaultdict(list)
with open("masked_windows.tsv") as fh:
    next(fh)
    for l in fh:
        s, a, b = l.split("\t")[:3]; iv[s].append((int(a), int(b)))
def flush(h, seq, out):
    if h is None: return
    s = bytearray("".join(seq), "ascii")
    for a, b in iv.get(h, []): s[a:b] = b"N" * (min(b, len(s)) - a)
    out.write(">" + h + "\n")
    for i in range(0, len(s), 80): out.write(s[i:i+80].decode() + "\n")
with open("host_v2.fa") as fh, open("host_v2.masked.fa", "w") as out:
    h, seq = None, []
    for l in fh:
        if l.startswith(">"):
            flush(h, seq, out); h, seq = l[1:].split()[0], []
        else: seq.append(l.strip())
    flush(h, seq, out)
EOF
minimap2 -x sr -t "$T" -d host_v2.sr.mmi host_v2.masked.fa 2> index.log
gzip -f host_v2.masked.fa; rm -f host_v2.fa windows.fa windows.out
{ echo "built $(date -Iseconds) on $(hostname -s)"; cat host_v2.stats.tsv
  echo "masked windows: $(($(wc -l < masked_windows.tsv)-1))"; md5sum host_v2.sr.mmi host_v2.masked.fa.gz; } > SUMMARY.txt
cat SUMMARY.txt
echo "[$(date '+%F %T')] DONE"
