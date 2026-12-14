# I. Batch-lane *Brevundimonas* and *Agrobacterium*: one strain?

The atlas found *Brevundimonas* and *Agrobacterium* in nearly every library on three flowcells (HNN5MDSXY,
HNTVHDSXY, HTH7TDSXY) and rarely elsewhere (`../../04_atlas/README.md`). Is it the same strain in all of them?

## What was done (2026-11-04)

- **Samples (54, `lists/samples.tsv`)**: 27 on four candidate batch flowcells (the fourth, HMT73CCXX, turned out
  not to belong to the batch; see below), 23 on other flowcells with the most *Brevundimonas* or *Agrobacterium*
  reads, and 4 on other flowcells with none.
- **Mapping** (`scripts/01_map.sbatch`): refined reads, minimap2 `-x sr`, to 614 GTDB r226 species
  representatives of *Brevundimonas*, *Agrobacterium*, *Rhizobium*, *Brucella* and *Methylobacterium*
  (`lists/genomes.tsv`).
- **Strain test** (`scripts/02_strain.py`): on the dominant genome of each genus, each sample's read bases are
  compared with a per-lane consensus that leaves the sample out; lane consensuses are compared with each other
  (`results/strain_mismatch.tsv`, `results/lane_consensus_distance.tsv`).

## Results (`results/`)

- ***Brevundimonas***: all 26 libraries on lanes HNN5MDSXY:1, HNTVHDSXY:2 and HTH7TDSXY:4 carry one strain,
  closest to GTDB *Brevundimonas* sp002434505 (median read identity 98.0%). Each library differs from every lane
  consensus at 0.03%, the sequencing-error level, and its own lane is no closer than the others; the three lane consensuses differ at 0–1 of 1.9–2.4 million
  positions.
- ***Agrobacterium***: the same 26 libraries carry one *A. pusense* strain (identity 98.7%); libraries differ
  from the lane consensuses at 0.02–0.03%, and the consensuses at 0 of 0.2–0.9 million positions.
- **Other flowcells**: *Brevundimonas* there belongs to other species (*B. bullata*, sp963515305,
  *B. vesicularis*, *B. diminuta*), 4–13% from the batch strain, so the low-level *Brevundimonas* found
  elsewhere is not this contaminant. A few samples carry *A. pusense* 0.07–0.6% from
  the batch strain, 3–20× the error level.
- **HMT73CCXX** (ENCE16_BNg14) is not part of the batch: its *Brevundimonas* is sp963515305, 5% from the batch
  strain, with almost no *Agrobacterium*.

The same two strains in 26 libraries from 6 countries, foot and mantle, and only on these three lanes point to
one technical source shared by the lanes. Lab records are needed to tell a reagent or prep batch from
co-sequenced libraries.

The mapped reads (`bam/`) are not in the repository; `scripts/01_map.sbatch` rebuilds them.

**Staging.** `scripts/01_map.sbatch` runs in `$SCRATCH_DIR/I_batch_strain`, which must hold the scripts,
`ref/genomes.tsv` and `ref/samples.txt` (copies of the files in `lists/`), and
`reads/<sample>.refined_{1,2}.fastq.gz` for the 54 samples, from `results/04_refined`. The genome paths in
`genomes.tsv` are under `/slurm-databases`; edit them if the GTDB r226 database is elsewhere.
