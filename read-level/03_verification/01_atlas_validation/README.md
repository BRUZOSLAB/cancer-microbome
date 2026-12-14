# Atlas validation (2026-09-25)

Checks whether the species of the first healthy-tissue atlas (built on run-1 reads, before
refinement) are biologically credible. Nothing in `results/` or `atlas/` was changed; all outputs are in
`$COCKLE_ROOT/atlas_validation/`.

## Scripts

| script | what | outputs |
|---|---|---|
| `01_kraken2_perread.sh DNCE17_3646F EICE18_872F ECCE18_75M` | Re-classifies 2 typical foot samples and 1 mantle sample from `results/04_dedup` with the pipeline's database and flags, adding per-read output, at confidence 0 and 0.1 | `kraken2/` |
| `03_bracken_variants.sh <samples>` | Bracken (`-r 150 -t 10`, species and genus) on confidence 0, on 0.1, and on 0 with the reads assigned directly at root, cellular organisms and Bacteria removed | `bracken/` |
| `02_kaiju_concordance.py` | Kaiju against Bracken for the headline species | `tables/kaiju_concordance.tsv` |
| `05_bracken_added_share.py` | Splits each top-30 species' Bracken total into Kraken 2-direct and Bracken-added reads, over all atlas samples | `tables/bracken_added_share_top30.tsv` |
| `06_host_background_scaling.py` | For each top species: Spearman ρ with the non-host pair count, and the CV of reads per million non-host pairs | `tables/host_background_scaling.tsv` |
| `07_genus_kaiju_concordance.py` | Top-25 Bracken genera per tissue against Kaiju | `tables/genus_kaiju_concordance.tsv` |
| `04_extract_reads.py` | Reads of the *X. euvesicatoria* subtree, the rest of *Xanthomonas*, the *M. tuberculosis* complex, and 40 random high-level reads per sample, with their confidence-0.1 fate; mate-1 FASTA | `tables/extracted_reads_summary.tsv` |
| `08_extract_other_species.py` | Up to 15 reads per species per foot sample for 12 other high-prevalence foot species | `tables/extracted_other_species_summary.tsv` |
| `09_blast_nt.sh` | Megablast of all 1,070 extracted reads against nt (e-value 1e-5, 10 targets) | `blast/` |
| `10_summarise_blast.py` | Best hit per read, by category | `tables/blast_summary.tsv`, `blast_best_hits.tsv` |
| `11_synthetic_adapter_dimers.py` | 1,000 synthetic adapter-dimer pairs classified with the same database | `synthetic/` |

`04_extract_reads.sh` is an earlier version that matched only the species taxid and missed reads
assigned at pathovar or strain level; it is kept as the record. GC, adapter and poly-G content per read
category were measured with inline shell commands (`tables/read_gc_by_category.tsv`,
`adapter_polyG_by_category.tsv`). Per-species verdicts are in `tables/species_verdicts.tsv`.

Check: the confidence-0 rerun of DNCE17_3646F reproduces `results/05_kraken2` (report columns 2–8) and
`results/06_bracken` (species table).

## Results

1. ***X. euvesicatoria* and *M. canetti* are adapter-dimer artifacts.** Run 1 gave fastp no adapter
   sequence, no poly-G trim and no length filter, so 10–30 bp inserts kept the TruSeq read-through and
   poly-G tail. These reads do not map to the host, so they collect in the non-host set. At confidence 0
   their k-mers hit *X. euvesicatoria* pv. *alfalfae* CFBP 3836 and *M. canetti*; synthetic dimers
   reproduce this. Bracken moves root-level adapter reads onto *X. euvesicatoria*, which accounts for 94%
   of its cohort count. BLAST: 0 of 162 and 0 of 258 reads hit *Xanthomonas* or *Mycobacterium*.
2. **Several other "core" foot species are cockle DNA** that escaped the single-assembly host filter:
   *Dyella*, *Bordetella* sp. N, *Pseudoxanthomonas*, *Obesumbacterium*, *Bernardetia*,
   *Chlorogloeopsis*, *Brucella* and *Buchnera*. The reads are repeats, low-complexity sequence, or best
   hit the *C. edule* chromosome assembly in nt.
3. **Confidence 0.1** removes the adapter species and most host-repeat species, but keeps low-complexity
   tandem repeats.

These findings led to the refinement in [`../../02_refinement/`](../../02_refinement/).

## Limits

- Per-read work covers 3 samples. Cohort-wide statements come from the existing reports (Bracken split,
  depth scaling, Kaiju).
- Megablast is sensitive only to close hits; a read without a hit may still be a divergent microbe or host.
