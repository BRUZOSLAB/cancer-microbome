# verification_v3 runbook

All commands run from the **login node** after `source read-level/config/paths.env`.
The scripts must sit in `$COCKLE_ROOT/verification_v3/scripts/`
(`rsync -a scripts/ "$COCKLE_ROOT/verification_v3/scripts/"`), because they stage that folder to other
nodes and call each other there. Everything ends up on slurm-406. `$ATLAS_PY` is the Python of the
`atlas` environment, which several scripts expect at `$COCKLE_ROOT/envs/atlas`:

```bash
conda create -p "$COCKLE_ROOT/envs/atlas" --file read-level/config/envs/atlas.explicit.txt
ATLAS_PY="$COCKLE_ROOT/envs/atlas/bin/python"
```

`status.sh` is the single place to check progress.

```bash
cd "$COCKLE_ROOT/verification_v3/scripts"
bash status.sh            # per-stage done / missing / mismatch; lists in ../status/
```

## 0. One-off (already done 2026-09-28)

```bash
bash 00_taxdump.sh                  # fresh NCBI taxdump -> ../taxonomy/taxdump_20260928
python3 01_units.py                 # ../units/{samples.txt,units.tsv}: 563 samples, 4619 G + 3037 S units
```

## 1. Kraken2 leg (cheap: 10-30 s per sample at 4-8 cores)

Run it on slurm-406, where the reads already are, so no staging is needed:

```bash
setsid nohup bash run_remote.sh kraken slurm-406 THROTTLE=4 CPUS=4 \
    > ../logs/rr_kraken_406.log 2>&1 < /dev/null &
```

If slurm-406 has no free cores, use slurm-404 instead. That stages 190 GB of reads
plus the 16 GB DB (about 10 min), then harvests and removes the copy:
`run_remote.sh kraken slurm-404 THROTTLE=6 CPUS=4`.

A **report MISMATCH** fails the task and leaves `kraken/<S>.report.diff` (for a
remote run, `logs/node_<node>/`). It is retried MAX_RETRY times. If it still fails,
the run exits 1 and names the samples. Investigate before going on: 04 and 06
refuse to run while any sample is missing.

## 2. Kaiju leg (the long pole: ~500 core-hours; 240 GB RAM per process)

Split the samples over the nodes that have ≥ 240 GB free RAM, one list per node:

```bash
split -n l/2 -d ../units/samples.txt ../work/kaiju_part_     # or by status/kaiju_missing.txt
setsid nohup bash run_remote.sh kaiju slurm-404 LIST=$PWD/../work/kaiju_part_00 CPUS=28 \
    > ../logs/rr_kaiju_404.log 2>&1 < /dev/null &
setsid nohup bash run_remote.sh kaiju slurm-406 LIST=$PWD/../work/kaiju_part_01 CPUS=24 \
    > ../logs/rr_kaiju_406.log 2>&1 < /dev/null &
```

- `KAIJU_SPLIT=k` runs k kaiju-multi jobs on one node, each with CPUS cores and
  240 GB RAM. It only helps when the node has k × CPUS free cores.
- A mismatch between the new and old species table fails that sample (no `.done`).

## 3. BLAST leg

After **all** Kraken2 samples are done:

```bash
python3 04_blast_prep.py "$COCKLE_ROOT" 2500
```

It refuses to run otherwise. It writes `blast/chunks/chunk_NNNN.fa` and `blast/chunks.txt`.
That gives ≈48 chunks of 2,500 reads (METHODS.md explains the choice). Then:

```bash
setsid nohup bash run_remote.sh blast slurm-404 NT_CACHE=1 THROTTLE=2 CPUS=12 MEM=48G \
    > ../logs/rr_blast_404.log 2>&1 < /dev/null &
```

- `NT_CACHE=1` does two things. It submits `05_nt_cache.sbatch`, which holds 760 GB
  of RAM and reads nt once into the page cache. It also makes every array task wait
  until nt is cached. The cache job is released when all BLAST rounds are over.
  The node needs about 800 GB free RAM for the cache job plus THROTTLE × MEM.
- Only chunks without a `.done` are submitted, so rerunning the same line resumes.
- Several nodes can share the work: give each run a `CHUNKS=<file>` with a disjoint
  part of `blast/chunks.txt`, e.g. `split -n l/2`. Each node then needs its own cache job.

## 4. Combine (login node)

```bash
"$ATLAS_PY" 06_combine.py --jobs 8
```

The run that produced `confirmation/` ran on the login node with 8 jobs (`confirmation/params.json`).
Python scripts do not translate `/mnt/slurm-406` paths, so do not run it inside a slurm-406 job with
paths sourced on the login node.

`06_combine.py` uses the standard library only, so any python3 works. It refuses
(exit 2) and lists the missing pieces unless every sample has all three legs.
It writes `confirmation/{confirmation_long.tsv, per_sample/, blast_reads.tsv.gz, summary.tsv, params.json}`.

## 5. Atlas v4 (prepared, not run)

```bash
cd ../../atlas && "$ATLAS_PY" make_atlas.py      # triple only (default)
```

It writes `atlas/{tables,figures,provenance,atlas_healthy_tissues.xlsx}` (v4 replaced v3.1 there on 2026-09-30).
`atlas/` is never touched.

## Resume / failure handling

| situation | what to do |
|---|---|
| a run_remote log ends with `UNFINISHED` | `bash status.sh`, read the task logs in `logs/` or `logs/node_<node>/`, fix, rerun the same run_remote line (it skips finished items) |
| only some samples missing | `run_remote.sh <stage> <node> LIST=$PWD/../status/<stage>_missing.txt` |
| a node mirror is left behind (`KEPT mirror`) | status.sh lists it. Its finished items were harvested and md5-verified. Rerun the same line to finish, and it removes the mirror when done |
| login node rebooted mid-run | the Slurm jobs keep running. Rerun the same run_remote line: it re-stages (rsync is incremental), skips finished items, harvests, and cleans up |

Rules this follows:
- Nothing under `results/`, `atlas/` or `verification_v2/` is written.
- Every harvested file is md5-verified (`manifests/harvest_*.md5`).
- Mirrors are removed only after full verification.
- No pipe into early-closing commands.

## Kaiju-only units (added 2026-10-05; see METHODS.md)

```bash
python3 01b_kaiju_units.py --jobs 8         # units/kaiju_units.tsv, kaiju_only_units.tsv
awk -F'\t' 'NR>1{print $1}' ../units/kaiju_only_units.tsv | sort -u > ../units/kaiju_only_samples.txt
# Kraken2 rerun + Kaiju-read draw, in place on slurm-406 (~20 s per sample)
sbatch -w slurm-406 --array=1-$(wc -l < ../units/kaiju_only_samples.txt)%5 \
    --export=ALL,LIST="$(printf '%s' "$COCKLE_ROOT" | sed 's|^/mnt/slurm-406/|/scratch/|')"/verification_v3/units/kaiju_only_samples.txt \
    02k_kaiju_draw.sbatch
python3 04k_blast_prep.py                   # blast_kaiju/{queries.tsv,chunks/,chunks.txt}
setsid nohup bash run_remote.sh blast slurm-405 BLAST_SET=blast_kaiju NT_CACHE=1 THROTTLE=6 CPUS=16 \
    > ../logs/rr_blastk_405.log 2>&1 < /dev/null &
python3 06k_combine_kaiju.py                # confirmation_kaiju/
cd ../../atlas && "$ATLAS_PY" make_atlas.py     # atlas v5
```
