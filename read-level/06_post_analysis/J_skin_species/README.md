# J. Which *Cutibacterium* and *Staphylococcus* species are in healthy foot?

The read-level check in `../C_contam_misassign/` used 7 samples, only 2 of them healthy foot. This folder
identifies the **species** of the two human-skin genera in healthy foot samples (2026-11-05).

## Method

- **References**: 111 GTDB r226 species representatives (all *Cutibacterium*, *Staphylococcus*,
  *Mammaliicoccus*, *Propionibacterium* and *Acidipropionibacterium*; `lists/genomes.tsv`). Each read goes to its
  best species (competitive mapping, minimap2 `-x sr`). Reads kept at MAPQ ≥ 10, aligned ≥ 80 bp and identity
  ≥ 90%.
- **25-sample test** (`scripts/01_map.sbatch`, `02_species.py`): healthy native foot samples off the batch
  flowcells with the most Bracken reads of either genus (top 15 each; 8 countries). A species counts as present
  if its median read identity is ≥ 99%, its reads cover ≥ 75% of the breadth expected for their number, and it
  is found in ≥ 10 samples and ≥ 5 countries. These thresholds were set for this check, so failing species are
  listed too (`results/pooled_species.tsv`, `per_sample_species.tsv`).
- **All samples** (`all216/`; `03_all_map.sbatch`, `03_verdicts.py`): all 224 healthy foot samples where the
  atlas detects either genus. A sample is confirmed for a species only if it has ≥ 10 reads of the genus, the
  species is the best match, its median identity is ≥ 99% and its breadth ratio is ≥ 0.75; thresholds fixed
  before the run.

## Results

25-sample test: *Cutibacterium acnes* (27,191 reads, 74% of the genus, 100% identity, breadth ratio 0.94, all
25 samples), *C. modestum* and *C. namnetense* pass; *C. porci* fails (reads only on conserved regions).
*Staphylococcus epidermidis*, *S. capitis*, *S. hominis* and *S. warneri* pass (most *S. warneri* reads come
from one sample).

All samples (`all216/results/all_verdicts.tsv`):

| *Cutibacterium* (216 samples, 11 countries) | samples |
|---|---|
| confirmed *C. acnes* | 130 (29 sites; median identity 100%, median breadth ratio 0.90) |
| confirmed *C. modestum* | 25 |
| *C. acnes* best match, identity just below 99% (median 98.7%) | 26 |
| *C. acnes* best match, breadth fails | 12 |
| *C. porci* best match (reads on shared regions) | 22 |
| *C. modestum* best match, fails | 1 |

| *Staphylococcus* (78 samples) | samples |
|---|---|
| confirmed | 32: *S. warneri* 14, *S. epidermidis* 11, *S. hominis* 3, *S. capitis* 2, *S. cohnii* 1, *S. singaporensis* 1 |
| tie (IWCE19_209F, *S. epidermidis* and *S. warneri*, 6 reads each; the table lists it as *S. warneri*) | 1 |
| not confirmed | 30 |
| fewer than 10 reads | 15 |

- A recount with separate code gives the same verdicts in 216/216 *Cutibacterium* and 77/78 *Staphylococcus*
  samples (the tie). Kraken 2/Bracken calls *C. acnes* the top *Cutibacterium* species in all 130 confirmed
  samples.
- Share of the classifier's genus reads that is genuine genome DNA (mates at ≥ 99% to a passing species):
  *Cutibacterium* 73%, *Staphylococcus* 22%. The atlas's BLAST check agrees: 216/216 *Cutibacterium* and 55/78
  *Staphylococcus* foot detections are BLAST-approved. Bracken's "*S. carnosus*" reads do not map to any
  *Staphylococcus* genome.

*Cutibacterium* in healthy foot is mostly *C. acnes*, the main bacterium of human skin. Where the
*Staphylococcus* DNA is genuine it is human-skin staphylococci, but in most samples the reads called
*Staphylococcus* do not hold up. The reads are too few to type strains.

**Staging.** `scripts/01_map.sbatch` runs in `$SCRATCH_DIR/J_skin_species` and `all216/03_all_map.sbatch` in
`$SCRATCH_DIR/J_skin_all`. Each folder must hold the scripts, `ref/genomes.tsv` and `ref/samples.txt` (copies
of `lists/genomes.tsv` and of `lists/samples.txt` or `all216/samples.txt`), and
`reads/<sample>.refined_{1,2}.fastq.gz` from `results/04_refined`. The genome paths in `genomes.tsv` are under
`/slurm-databases`; edit them if the GTDB r226 database is elsewhere.
