# Healthy-tissue microbial atlas, v5 (Kraken2 + Kaiju)

The atlas of microbial DNA in the healthy cockle samples (foot, mantle, hemolymph), built from the refined reads (`../02_refinement/`) and the checks in `../03_verification/`. This folder holds the scripts, the tables, the figures and the Excel workbook of the current build (v5, built 2026-10-17).

Replaces v4 (Kraken2, triple-confirmed) on 2026-10-05. Kaiju searches protein and finds organisms Kraken2 misses, so the two are now combined at read level, and BLAST serves as the approval view. The samples are unchanged. v4 can be rebuilt exactly with `--kaiju-detections exclude`.

| tissue | n | DNA prep |
|---|---|---|
| foot | 438 | native (28 of them have no tissue letter in their code; foot confirmed by the sample provider, 2026-10-13) |
| mantle | 17 | native (16 from the batch flowcells, see below) |
| hemolymph | 6 | whole-genome amplified (WGA) |
| unassigned (tissue unknown) | 1 | native: ENCE16_BNg14 (formerly BNg14; Noia, Spain, 2016) |

The 101 non-healthy samples went through the same steps (563 in total) but are not part of this atlas.

**Metadata corrections (2026-10-13).** Until then, 29 healthy samples had tissue `none` because their codes carry no tissue letter. The sample provider supplied the missing facts, recorded in `../01_data_preparation/manifests/sample_corrections.tsv` and applied by the metadata scripts:
- 28 are **foot**: ASCE17_1983, 1984, 1985, 1987, 1988, 1989, 1990 (Sylt, Germany); FACE17_1575, 1576, 1577, 1578, 1602, 1603, 1604, 1606 (Arcachon, France); HSCE17_3146–3151 (Slikken van Viane, Netherlands); MOCE18_1281–1287 (Oualidia, Morocco). They moved from "unassigned" to foot.
- **BNg14** is renamed **ENCE16_BNg14**: Noia, Spain, 2016. Its tissue is still unknown, so it is the only "unassigned" sample.

No count changed. Foot prevalences moved by at most 2.5 percentage points, and no foot taxon changed class (core/common/rare).

## Reads: Kraken2 + Kaiju, read by read

- Every read keeps Kraken2's call. A read Kraken2 left unclassified takes Kaiju's call.
- Kaiju's eukaryote calls are not used: unremoved cockle reads land there. Neither is human, as before.
- A read counts for a species only if it also counts for a genus. This keeps NCBI placeholders such as "Spirochaetota bacterium" out and species shares at or below 100%.
- **Kaiju host noise is removed.** Kaiju's extra reads of genera that pure cockle DNA makes Kaiju call are dropped from the counts and denominators: *Streptococcus*, *Marinifilum*, *Ancylomarina* and 181 others (see "Kaiju and host noise" below). Those genera can still be detected through Kraken2, but not through Kaiju. The reads dropped are in `sum_kaiju_noise_reads_excluded`.
- The two databases name some taxa differently, so taxa are matched by NCBI taxid through one taxonomy (taxdump 2026-09-28), never by name.
- Relative abundance is merged reads divided by the sample's merged genus-resolved reads. `share_reads_kaiju` shows how much of a taxon's count Kaiju added.

## Detection

A taxon is **detected in a sample** when any one of these passes (≥ 10 reads and ≥ 1% of genus-resolved reads, each on its own counts):
- Kraken2's rule
- Kaiju's rule
- the merged counts

Nothing is gated on confirmation. Using the union means no Kraken2 detection is lost to the larger merged denominator, and all 2,995 genus and 1,290 species detections of v4 are still detected.

| rank | detected records | Kraken2 + Kaiju | Kraken2 alone | Kaiju alone | merged counts only | BLAST-approved |
|---|---|---|---|---|---|---|
| genus | 5,517 | 989 | 2,823 | 1,252 | 453 | 3,518 (64%) |
| species | 3,439 | 229 | 2,189 | 897 | 124 | 1,538 (45%) |

"Kaiju alone" means Kaiju's own rule passes and Kraken2's does not (`detected_by`).

## Evidence beside every record (`tables/detections_{rank}_long.tsv`)

- `evidence_tier`: the three-method tier of the record. For a Kraken2 detection, Kaiju and BLAST checked Kraken2's reads (`../03_verification/03_verification_v3/confirmation/`). For a Kaiju-only detection, Kraken2 and BLAST checked Kaiju's reads (`../03_verification/03_verification_v3/confirmation_kaiju/`). `merged` means neither method detects it alone.
- `blast_approved`: BLAST confirmed the record on its own reads. The atlas tables carry `n_blast_approved` and `prevalence_blast_approved` next to the full prevalence. That is the **hybrid view**: Kraken2 + Kaiju detect, BLAST approves.
- `blast_contradicts`: most BLASTed reads sit close (≥ 90% genus / ≥ 97% species identity over ≥ 80% of the read) to another taxon.
- **No BLAST hit is never evidence against a taxon.** nt lacks genomes for most organisms only protein search finds, so the spirochaetes and *Clostridium* have 0% BLAST approval. The test for them is the Kaiju host-noise comparison (below), which they pass far above the noise.

## Kaiju and host noise (read before using Kaiju-only taxa)

Kaiju's false-positive floor was measured on pure cockle DNA (`../03_verification/03_verification_v3/tables/kaiju_noise_floor.tsv`):

| pure cockle set | Kaiju microbial calls | Kraken2 (conf 0.05) |
|---|---|---|
| 2.2 M real reads that escaped the first host screen | **5.24%** | 0.0086% |
| 2 M reads simulated from host_v2 | 0.18% | |
| 2 M fragments of the assembly | 0.07% | |

- **Kaiju is about 600× noisier than Kraken2 on cockle reads.** In native samples, the reads Kaiju adds are a median 1.6% of all reads, below the 5.2% worst case in 82% of samples.
- **Sample-wide, Kaiju's extra reads cannot be told apart from host noise.** Genus by genus they can (`../03_verification/03_verification_v3/tables/kaiju_genera_vs_host_noise.tsv`):
  - Clearly real: *Endozoicomonas* (85× the worst case), Arcobacteraceae (78×), *Kistimonas* (42×), *Spirochaeta* (38×), *Treponema* (35×). Pure cockle reads never or almost never produce these genera.
  - Host noise: **Kaiju-only *Streptococcus*** is cockle DNA. Kaiju calls 4.7% of pure cockle reads *S. dysgalactiae*, and the samples hold about 2% of that worst case. Three independent checks agree: its BLAST hits are 83% animal (trematode, mollusc), 23% of its reads map to the cockle assembly at 83–94% identity, and it scales with host depth. ***Marinifilum*** is the same (98% animal hits).
- **What happens to them:** the Kaiju reads of every genus whose call is compatible with host noise (184 genera) are removed from the counts. Such a genus is detected only where Kraken2 detects it. For *Streptococcus* in foot, that leaves the few human-skin-type detections Kraken2 confirms. A real taxon such as *Vibrio* keeps its Kraken2 reads and loses only the noise-level reads Kaiju added.
- Kaiju's extra reads still enlarge the denominators, so abundances are lower than in v4. Kraken2-only abundances are in `kraken_rel_abundance` in the long table.

## Taxon names across databases

The three databases date from 2023 to 2025 and the taxonomy from 2026, so some names differ.
- **Species renames keep the taxid**, so the comparison is unaffected. Example: *Moraxella osloensis* = *Faucicola osloensis*.
- **Genus moves.** When NCBI has moved species of a Kraken2 genus to another genus, that genus also counts as agreement. The rule applies only when the moved species hold ≥5% of the detection's reads (`also_accepted` in the confirmation table). This restored *Moraxella* (incl. *Faucicola*) as a mantle core genus. Only 4 genera are affected.
- **Figures and tables show current NCBI names**, and `kraken_db_name` keeps the Kraken2 name. Flags are assigned on the Kraken2 name.

## Checks after the literature review (2026-09-30)

External literature reviews raised questions that our own data can answer.

- ***Brevundimonas* and *Agrobacterium* come from the sequencing runs, not the tissue.**
  - Within the same site and year, samples on the three batch flowcells carry *Brevundimonas* in 26/26 and *Agrobacterium* in 25/26. Samples on other flowcells carry them in 24/144 and 0/144 (atlas v5, recounted 2026-11-04).
  - Foot samples on the batch flowcells have *Brevundimonas* in 10/10, at a mean 57% of their bacterial reads. Other foot samples have it in 42/428, at a mean 0.17%.
  - **One strain per genus (2026-11-04, `../06_post_analysis/I_batch_strain/README.md`).** All 26 libraries on the three flowcells carry the same *Brevundimonas* strain (closest GTDB sp002434505) and the same *Agrobacterium pusense* strain. The flowcells differ at 0–1 of about 2 million positions, and each library differs from them at the sequencing-error level (0.03%). They come from 6 countries and include foot and mantle. *Brevundimonas* on other flowcells belongs to other species (*B. bullata*, *vesicularis*, *diminuta*, sp963515305), 4–13% away from the batch strain.
  - **The batch is three flowcells, not four.** HMT73CCXX (one library, ENCE16_BNg14, no tissue) carries a different *Brevundimonas* and almost no *Agrobacterium*. It was dropped from `BATCH_FLOWCELLS` on 2026-11-04. This changes no flag at genus or species rank and no foot sample.
  - The *Brevundimonas* : *Agrobacterium* read ratio is fixed within a flowcell (about 1.3, 3.5 and 0.75) across countries and tissues.
  - The one mantle sample on a normal run has neither genus.
  - Both genera have genuine marine members, and *Brevundimonas* is also on the Salter et al. 2014 reagent list. The exclusion rests on this run pattern, not on the list.
- **The batch runs also hide real taxa, but only in proportions.** Foot samples on those runs have *Vibrio* in 4/10 and *Endozoicomonas* in 2/10, against 291/428 and 185/428 elsewhere (atlas v5). Per million non-host pairs, *Vibrio* is about 3× and *Pseudomonas* about 4× *higher* on those runs than in matched site-year foot (Bracken counts). The real taxa are there, but with about half the reads from the two contaminants they fall below the 1% rule. Because 16 of the 17 mantle samples are from those runs, **the mantle profile is not comparable with the other tissues**. The figures say so in the mantle label.
- ***Endozoicomonas* is probably an unsequenced species.** Its 2,094 agreeing reads have a median best-hit identity of 96.0% to the closest genome in nt (IQR 93.9–97.9%; 39% of reads below 95%). *Vibrio* reads, for comparison, sit at 99.3%.
  - These are random genome-wide reads, not 16S. The figure approximates genome-level identity (ANI) and sits on the ~95% species boundary.
  - Naming or proposing a species needs a genome (MAG) followed by ANI/dDDH. Until then, write "*Endozoicomonas* sp.".
- **Arcobacteraceae likewise lack a close reference.** The 907 agreeing reads have a median identity of 95.4% (63% below 97%), and *P. lekithochrous* itself is not confirmed at species rank (BLAST median 87.6%). This supersedes the 97–99% quoted in v3.
  - BLAST-approved, *Arcobacteraceae* are in 4/17 mantle and 68/438 foot samples (Fisher p = 0.33). Counting every v5 detection, foot has 248/438 (p = 0.011), but the mantle is confounded with the batch runs, which push real taxa below the 1% rule.
- **Species names can be told apart, with one exception.** For each core or common species, 90–100% of the agreeing reads have their best BLAST hit only in that species, not tied with another. *V. splendidus* is at 92%, tied mostly with *Vibrio* sp. J383.
  - The exception is *Stenotrophomonas* sp. BIO128-Bstrain: half its reads tie with a *Streptomyces* nt entry, most likely a mislabeled genome.
  - In text, prefer "*Vibrio* (Splendidus clade)". Literature on "*V. splendidus*" often concerns other clade members; the oyster pathogen LGP32, for example, is *V. tasmaniensis*.
- ***V. aestuarianus*** is the species of the named cockle pathogen, subsp. *cardii*. Kraken2 gives it a few reads in 97 samples (at most 1,605), but it never passes the detection rule, and subsp. *cardii* has no reads. It was therefore not tested by the three methods.
- ***Methylobacterium***, a known reagent contaminant, is triple-confirmed in only 5 samples and is flagged.

## Flags (annotation only; nothing is removed)

As v3.1, plus two v5 flags at the end of the table. Kaiju host noise is not a flag: those reads are removed (see above).

| flag | meaning |
|---|---|
| `reagent_list` | the genus is on published reagent/kit contaminant lists (Salter et al. 2014 BMC Biol; Eisenhofer et al. 2019). Several are also genuine marine genera (e.g. *Psychrobacter*, *Pseudomonas*, *Flavobacterium*), so this is a caution, not a verdict |
| `human_skin` | a typical human-skin genus (e.g. *Cutibacterium*, *Staphylococcus*, *Corynebacterium*) |
| `human_gut` | a typical human-gut or fecal genus (e.g. *Bacteroides*, *Faecalibacterium*, *Alistipes*, *Providencia*, *Klebsiella*) |
| `human_other` | another human-associated genus (*Gardnerella*) |
| `verify_name` | the resolved species is named after human clinical isolates (*Haematobacter*); needs a read-level check before naming |
| `flowcell_batch` | detected in ≥50% of samples on the three batch flowcells (HNN5MDSXY, HNTVHDSXY, HTH7TDSXY; four until 2026-11-04, same flags) and <10% elsewhere, **or** detection depends on flowcell within the same site and year (BH q < 0.05, `../03_verification/02_verification_v2/batch/batch_within_site_year.tsv`) |
| `run1_artefact` | shown by the atlas validation (`../03_verification/01_atlas_validation/`) to be an adapter or cockle artifact in run 1; residual hits remain suspect |
| `verify_pathogen_name` | a pathogen name (*Salmonella*, *Piscirickettsia*): do not name it without read-level confirmation |
| `host_noise` | pure cockle reads produce this genus at a comparable rate (`../03_verification/02_verification_v2/tables/atlas_genera_vs_host_noise.tsv`) |
| `verify_origin` | read-level check shows genuine DNA of the genus (or a close relative), but its source is not resolved (*Leclercia*, *Renibacterium*-related) |
| `animal_dna` | v5. In either confirmation round, ≥ 20 BLASTed reads of the genus have a hit and ≥ 50% of them hit animals (trematode, mollusc, other Metazoa) (`../03_verification/03_verification_v3/tables/blast_hit_groups_by_genus.tsv`) |
| `wga_ssdna_virus` | v5. Circular ssDNA viruses (Cressdnaviricota, Microviridae, e.g. *Galvornvirus*), which phi29 whole-genome amplification copies far more than anything else |

In the figures, flagged taxa have **gray names**. A dark name only means that no flag was raised. The evidence for a taxon is its prevalence bar and confidence interval, so a dark name at 2 of 17 is weak evidence.

In v5 figures, `*` after a name means at least half of its detections exist only through Kaiju's reads. A **hollow dot** means most of its reads come from Kaiju.

## Reading it

- **Each animal contributed one tissue**, so all tissue comparisons are between animals.
- **Tissue overlaps with country and batch.** Mantle is mostly Spain and almost entirely on the batch flowcells.
- **Hemolymph is WGA-amplified** (all 6 from Spain), so only prevalence is shown.
- **The data are host-resequencing leftovers**, produced without low-biomass precautions or blanks. Describe results as "microbial DNA detected in host-resequencing libraries", not as the resident microbiota.
- **Confirmation shows the DNA is what the classifier says it is. It does not show where the DNA came from.** Human skin genera (*Cutibacterium*, *Staphylococcus*) are confirmed and still flagged.
- **Without the confirmation gate, v4's never-confirmed Kraken2 artifacts are back.** *Deinococcus* (19% of foot), *Paraclostridium* (16%) and *Brucella* (11%) are cockle reads or artifacts. They have 0% BLAST-approved prevalence and carry `animal_dna`/`host_noise` flags where measured. Unconfirmed Kraken2 detections also raise *Cutibacterium* in foot from 23% (v4, 410 samples) to 49%, against 49% BLAST-approved.
- **For a headline claim, use the BLAST-approved prevalence or an unflagged Kaiju taxon that is far above host noise.** A Kaiju-only taxon with no BLAST hit is plausible (an unsequenced marine organism) but not verified.

## Files

- `atlas_healthy_tissues.xlsx`: everything in one workbook.
- `tables/atlas_{genus,species}.tsv`: tissue × taxon. Merged prevalence and abundance; `prevalence_blast_approved`; `share_reads_kaiju`; counts by `detected_by` and tier. `kraken_db_name` is empty for taxa not in the Kraken2 DB.
- `tables/confirmation_{rank}_by_tissue.tsv`: every rule-detected taxon, with counts per tier and per method combination.
- `tables/detections_{rank}_long.tsv`: every candidate record (sample × taxon): merged, Kraken2 and Kaiju reads; `detected`, `detected_by`, `evidence_tier`, `blast_approved`, `blast_contradicts`; and the outcome of each leg.
- `tables/prevalence_*`, `rel_abundance_*`, `samples.tsv`, `summary_counts.tsv`: as in v3.
- `figures/`: SVG and 600-dpi PNG, as in v3.
- `figures/bubble_*`: bubble heatmaps, made by `make_bubble.py` from the tables above (see below).
- `provenance/`: `params.json` (parameters, input locations and the md5 of the confirmation table it used) and `environment.txt` (Python version). The input md5 list and the copy of the script that each build stores stay with the data.
- `presentation/`: slide figures of the cohort and of sequencing depth, made by `make_cohort_figures.py` and `make_depth.py` (see below).

## Rebuild

The inputs are the CaMi results (`$COCKLE_ROOT/results`; the scripts do not read `RESULTS_DIR`) and the verification outputs under `$COCKLE_ROOT`
(`verification_v2/`, `verification_v3/`; see `../03_verification/03_verification_v3/RUNBOOK.md`:
06_combine.py, 01b, 01c, 06k, 07, 09). Run from the repository root:

```bash
source read-level/config/paths.env                       # COCKLE_ROOT, ATLAS_DIR
conda activate "$CONDA_ENV"
python read-level/04_atlas/make_atlas.py                 # v5 (~2 min)
python read-level/04_atlas/make_atlas.py --kaiju-detections exclude   # v4, exactly
python read-level/04_atlas/make_bubble.py                # bubble figures, after make_atlas.py (~30 s)
python read-level/04_atlas/make_cohort_figures.py        # presentation/cohort_*
python read-level/04_atlas/make_depth.py                 # presentation/sequencing_depth.*
```

The scripts read inputs under `$COCKLE_ROOT` and write to `$ATLAS_DIR` (`$COCKLE_ROOT/atlas` by default).
`make_atlas.py --out <folder>` writes elsewhere; outputs of an earlier build in the target folder are moved to
`.previous/<timestamp>/`.

`make_atlas.py` refuses to build unless every rule detection has a confirmation row and the table matches its md5.

The committed tables and figures are the build of 2026-10-17. The script was edited on 2026-11-04 (three batch
flowcells instead of four, no change to any flag), so its sha256 differs from the one in `provenance/params.json`.

### Versions

| software or data | version |
|---|---|
| Python | 3.12.13 |
| Kraken 2 | 2.17.1 |
| pandas, numpy, matplotlib, openpyxl | 3.0.6, 2.5.3, 3.11.2, 3.1.5 |
| Kraken 2 database | standard-16, 2025-04-02 (confidence 0.05) |
| Kaiju database | nr_euk, May 2023 |
| BLAST database | NCBI nt, April 2025 |
| NCBI taxonomy (taxdump) | 2026-09-28 |

The atlas was first built in a separate environment (`../config/envs/atlas.explicit.txt`). The same pandas, numpy,
matplotlib and openpyxl versions were later installed in the `cancer` environment, and a build with it reproduced all 12 tables byte for
byte (2026-10-09).

## Bubble heatmaps (`make_bubble.py`)

Two views, each at genus and species rank. They show the atlas's own numbers and recompute nothing.

| figure | rows | columns | samples |
|---|---|---|---|
| `bubble_tissue_{rank}` | the 12 most prevalent taxa of each tissue (≥ 2 detections) | the four tissues | all 462 |
| `bubble_foot_{rank}` | the 30 taxa detected in most foot samples (≥ 5) | 11 countries, north to south | 428 foot samples |

- **Bubble area = prevalence**: the share of samples in that column where the taxon is detected.
- **Color = median relative abundance where detected** (log scale, 0.1–30%, clipped beyond). The color is not the mean, because the mean is prevalence × abundance and would repeat the bubble size. Size says how common a taxon is, and color says how much of the community it makes up where present.
- **Hemolymph bubbles are gray.** These samples are WGA-amplified, so they carry prevalence only, as elsewhere in the atlas.
- **The foot view leaves out the 10 foot samples on the three batch flowcells.** On those runs one *Brevundimonas* and one *Agrobacterium* strain make up about half the bacterial reads and push real taxa below the 1% rule (see "Checks after the literature review"). The foot figures in `figures/` were drawn before the change from four flowcells to three and say "four contaminated flowcells"; the same 10 samples are left out either way.
- Rows are grouped by NCBI class, ordered by prevalence. Gray names are flagged, and `*` means mostly detected through Kaiju's reads, as in the other figures.
- Country columns pool every site and year within the country, and small columns are noisy: Russia has 12 samples, Germany and Morocco 17 each. Tissue and country also overlap (all hemolymph and most mantle samples are from Spain), so neither view separates the two.

## Presentation figures (`presentation/`)

| file | made by | content |
|---|---|---|
| `cohort_overview.{png,svg}` | `make_cohort_figures.py` | all 563 samples: tissue, DNA preparation and sequencing depth per sample group |
| `cohort_depth.{png,svg}` | `make_cohort_figures.py` | sequencing depth per sample, by group |
| `cohort_samples.tsv` | `make_cohort_figures.py` | the numbers behind both |
| `sequencing_depth.{png,svg,tsv}` | `make_depth.py` | raw read pairs and non-host pairs of the 462 atlas samples |
| `ena_bam_run_counts.tsv` | (input) | ENA read and base counts of the 66 BAM-only runs (0 where ENA lists none) |

Depth is measured, not taken from metadata: FASTQ runs use the fastp report of the raw reads; BAM-only runs use
ENA's count where ENA has one, otherwise the BAM index (mapped + unmapped records × read length, about 3% high
because it also counts secondary alignments).
