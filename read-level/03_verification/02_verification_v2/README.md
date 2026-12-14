# Verification v2 (2026-09-26)

Three checks on the refined reads (Kraken 2 confidence 0.05). `05_summarise.py` combines them into
`tables/`. The outputs of the scripts are under `$COCKLE_ROOT/verification_v2/`.

## Scripts

| script | what |
|---|---|
| `00_select_samples.py` | Picks the samples: per country, the sample with the most pairs removed by the second host screen (`escaped_host.txt`); per target, the 5 samples with most reads plus 5 random others (`readcheck.tsv`) |
| `01_noise_floor.sbatch` | Classifies certain-host reads at confidence 0, 0.05 and 0.1: 2.2 M escaped cockle pairs (removed by host_v2) and 2.0 M pairs simulated from host_v2 with 1% SNPs. Every bacterial call is false |
| `02_build_panel.sh` | Downloads the RefSeq reference panel for competitive mapping: each target genus and its neighbors |
| `03_readcheck.sbatch`, `clade_ids.py`, `run_readcheck_remote.sh` | Per sample and target: Kraken 2 rerun with per-read output; the target's reads mapped to the panel (identity, breadth, *msa* gene for *Renibacterium*); host check; BLAST of 50 reads |
| `04_batch_check.py` | Does detection follow the flowcell? Fisher test per flowcell, Cramer's V, and permutation tests within country and location |
| `07_batch_site_year.py` | Stricter: flowcell labels shuffled within site × year (5,000 permutations, BH) |
| `06_pileup_check.sh` | Share of *Vibrio* reads on three short Vibrionaceae contigs where WGA hemolymph reads piled up |
| `05_summarise.py` | Writes the tables below |

## Results

**Host noise floor** (`tables/noise_floor.tsv`):

| set | confidence | pairs | bacterial pairs | floor |
|---|---|---|---|---|
| escaped | 0 | 2,200,000 | 1,982 | 9.0e-4 |
| escaped | **0.05** | 2,200,000 | 189 | **8.6e-5** |
| escaped | 0.1 | 2,200,000 | 44 | 2.0e-5 |
| simulated | 0 | 1,999,983 | 775 | 3.9e-4 |
| simulated | 0.05 | 1,999,983 | 61 | 3.1e-5 |
| simulated | 0.1 | 1,999,983 | 17 | 8.5e-6 |

At confidence 0.05 the median sample's bacterial fraction is 31× the escaped-host floor, even if every
refined read were host; 93% of samples exceed 5× (`tables/noise_signal_per_sample.tsv`). Per genus,
`tables/atlas_genera_vs_host_noise.tsv` compares each atlas genus with the floor; only *Brucella* and
*Paenibacillus* are compatible with host noise.

**Read check** (`tables/readcheck_per_sample.tsv`), 10 samples per taxon:

- *Renibacterium*: real bacterial DNA, spread evenly over the genome, with no cockle reads. The reads are
  about 96.7% identical to *R. salmoninarum* (about 5 mismatches per 150 bp), and the *msa* (p57) gene
  is not detected although its flanks are covered. This is a related lineage, not *R. salmoninarum*.
- *Leclercia*: 10 of 10 confirmed at about 99.3% identity to *L. adecarboxylata*, with no
  misassignment; its origin is unresolved.
- Arcobacteraceae: real, mostly *Poseidonibacter lekithochrous*-like. BLAST identity is lower because
  this genome is not in nt.
- Controls: *Vibrio* is confirmed in native samples. In WGA hemolymph samples most *Vibrio* reads pile on
  three short contigs, probably one amplified mobile element (`tables/vibrio_pileup_check.tsv`), so
  abundances in WGA samples are not interpreted. *Endozoicomonas* is about 95% identical to known
  genomes, an unsequenced species.

**Batch** (`batch/`): 23 genera depend on flowcell within sites; 18 remain significant within site and
year (`batch_within_site_year.tsv`, BH q < 0.05). These include a human-gut set on one flowcell
(HYG73DSXX) and *Brevundimonas* and *Agrobacterium* on the flowcells analyzed further in
`../../06_post_analysis/I_batch_strain/`.
