# verification_v3: triple confirmation of every atlas detection

Paths are relative to the project root (`$COCKLE_ROOT`); the scripts are in `scripts/`.

## What is confirmed

A **unit** is one (sample, taxon) pair that Kraken2 detects under the atlas rule
(`atlas/make_atlas.py`, v3). The rule is at least 10 reads and at least 1% of the
sample's genus-resolved reads. The same denominator is used at both ranks. Homo
(9606/9605) is excluded, and the Arcobacteraceae genera are merged into the family
entry 2808963. Units exist at genus and at species rank, for all **563** samples.
Only 462 healthy samples go into the atlas.

`01_units.py` produces 4,619 genus units and 3,037 species units. Two samples
(PACE17_428F, PACE17_458F) have no unit. They still go through every leg.
For the 462 atlas samples, the unit list was checked against `make_atlas.py`'s own
`load()` and detection rule. It is identical: 3,812 genus and 2,418 species units, with 0 differences.

All reads are **pairs**. Kraken2 `--paired` and Kaiju `-i/-j` each classify a pair
as one unit. BLAST uses mate 1.

## Leg 1: Kraken2 (the detection)

Kraken2 2.17.1 is rerun with standard-16 (20250402), `--confidence 0.05 --paired
--gzip-compressed --memory-mapping`, and `--output` for the per-read calls.

- The new report must be **byte-identical** to `results/05_kraken2/<S>.kraken2.report`.
  If it is not, the task fails and leaves a diff. No sample is ever excluded quietly.
- For every unit, the reads assigned inside its clade come from the report tree, so
  Kraken2's own 2025 taxonomy defines the clade. Gate: the number of per-read calls
  inside the clade must equal the report's clade count.
- Up to 20 clade reads per unit are drawn for BLAST. The draw is seeded with
  `v3|sample|rank|taxid` from the sorted read ids, so it is reproducible.

In testing, 14 samples all matched byte for byte, and every per-read clade count
matched its report.

## Leg 2: Kaiju (protein level, independent database)

`kaiju-multi` runs with exactly the parameters of
`cockle-microbiome/scripts/refine/03_kaiju.sbatch`: nr_euk, the 2023 `nodes.dmp`,
greedy mode, `-e 3 -m 11 -s 65`, SEG on. This time the per-read output is kept
(`<S>.kaiju.C.tsv.gz`, classified pairs only). The total pair count is recorded
and must equal the refined pair count.

Reproducibility: the new species table must equal
`results/07_kaiju/<S>.kaiju.species.tsv` (path column dropped, rows sorted).
Otherwise the sample fails.

For each unit, with **T** as the unit taxon, the leg looks at the reads Kraken2
placed in T's clade:

- *resolved*: Kaiju's call lies at the unit's rank or below. Calls inside T also
  count, which covers taxonomy rank changes.
- *agree*: the call is T or a descendant of T.
- **confirmed** if agree ≥ 5 **and** agree / resolved ≥ 0.5.
  **disagrees** if resolved ≥ 5 and the share is < 0.5.
  Otherwise **insufficient**: Kaiju cannot resolve enough reads to that rank.
  This is common at species rank, because protein-level resolution is limited.
- Also reported: `kaiju_compatible_frac`, the share of Kaiju-classified reads whose
  call is T, inside T, or an ancestor of T. This shows whether a non-agreement is a
  contradiction or only lower resolution. The two most common other taxa are also listed.

## Leg 3: BLAST (nucleotide, nt)

megablast of the ≤20 drawn mate-1 reads against nt (2025-04-09):
`-evalue 1e-5 -max_target_seqs 10`, outfmt `qseqid sacc staxids pident length qlen evalue bitscore`.
The **best hits** of a read are all hits at its maximum bitscore. Each read gets one category:

| category | meaning |
|---|---|
| agree | genus: T is in the lineage of a best hit ("G among the best-hit genera"). species: a best hit inside T with pident ≥ 97% **and** ≥ 80% of the read aligned |
| nohit | no hit at e ≤ 1e-5 |
| uninformative | the best hits do not resolve to the unit's rank (e.g. "uncultured bacterium") |
| far | not agree; best hit < 90% identity (genus) / < 97% (species), or < 80% of the read aligned |
| disagree_close | not agree; a close hit to another taxon |

Unit outcome (informative = agree + far + disagree_close):

- **confirmed**: informative ≥ 5 and agree / informative ≥ 0.5
- **no_hit**: not confirmed, and ≥ half of the reads have no hit at all. Either nt
  holds nothing related, or the reads are not genuine sequence of a known organism.
  Example from the test sample: *Paraclostridium*, 71 reads, 20/20 no hit, 0 Kaiju calls.
- **no_close_hit**: not confirmed, and nohit + uninformative + far ≥ half of the reads.
  nt has no close reference for these reads. This is recorded separately and is
  **not** evidence against the taxon. Example: *Poseidonibacter lekithochrous* reads
  gave ~89% in nt but 97–99% against the genome.
- **disagrees**: otherwise. Most reads have close hits to another taxon.

Caution: nt holds few whole-genome (WGS) assemblies, and no cockle genome. Reads
that are really unscreened host, or other eukaryotic DNA, can therefore also end up
as `no_hit` or `no_close_hit`. Neither status is ever promoted to confirmation
automatically.

### Design choices

1. **Denominator = informative reads**, not all reads with a hit. A best hit to
   "uncultured bacterium" or "synthetic construct" says nothing about the genus.
   Counting it as a disagreement would penalize taxa that are well represented in
   environmental clone libraries.
2. **Species agreement also needs ≥ 80% of the read aligned.** A 60 bp local
   alignment at 98% is not species evidence.
3. **Kaiju "resolved" includes calls inside T**, and all comparisons use T's
   current-taxonomy lineage. Retyped taxa still compare correctly, e.g.
   Enterovirus B, which is now "no rank", and *Psychrobacter* sp. WB2, which was
   merged into *P. maritimus*.
4. **Arcobacteraceae (2808963)** compares at family rank in both legs.

## One taxonomy for all three legs

`00_taxdump.sh` downloads a fresh NCBI taxdump (2026-09-28, md5-verified). It is
stored in `taxonomy/taxdump_20260928/`. Every taxid is passed through `merged.dmp`
and compared by lineage (`v3common.Taxonomy.within`): Kraken2's units (2025 DB),
Kaiju's calls (2023 `nodes.dmp`) and BLAST's `staxids` (nt taxdb 2025). Names are
never compared.

Of the 632 distinct unit taxids:
- all resolve in the new taxonomy
- 1 is merged (*Psychrobacter* sp. WB2 → *P. maritimus*)
- 1 changed rank (Enterovirus B → no rank)
- 13 are renamed

The table keeps Kraken2's name (`kraken_name`) and adds the current one (`ncbi_name`).

## Tier

The Kraken2 leg is always present, because it is the detection.
`legs = kraken [+ kaiju if confirmed] [+ blast if confirmed]`, and
`tier = triple | double | single`. `kaiju_status` and `blast_status` keep the
explicit outcome of every unit, so a double caused by `blast_no_close_hit` can be
told apart from a double caused by `blast_disagrees`.

For species rows, `genus_unit_tier` gives the tier of the genus unit that contains
them. At both ranks, a confirmed species no longer implies a confirmed genus.

## Completeness: nothing may be missing

- Every sample and every unit gets all three legs. There is no top-N shortcut.
- `04_blast_prep.py` and `06_combine.py` **refuse** to run until every piece is present:
  - Kraken2 done with a matching report and clade counts
  - Kaiju done with a matching table and pair count
  - every BLAST chunk done, with query counts that add up
- A query with no BLAST hit is recorded as `nohit`. It is never inferred from a missing file.
- Every stage writes a `.done` file last. Resubmitting skips finished items.
- `run_remote.sh` retries unfinished items (MAX_RETRY) and md5-verifies every
  harvested file.
- `status.sh` reports per-stage counts and writes the missing lists.

## BLAST engineering: chunk size, caching, database

Measured on slurm-406 with 12 threads and real query reads (the Kraken2-leg draws).
Script: `scripts/bench_blast.sbatch`. Raw results: `bench/bench.tsv`.

| run | reads | wall |
|---|---|---|
| nt cold, shared FS | 200 | 1452 s (26 min) |
| nt in page cache | 200 | 148 s |
| nt in page cache | 1,000 | 188 s |
| nt in page cache | 4,000 | 539 s |
| nt in page cache, `-mt_mode 1` (split by query) | 4,000 | > 23 min, stopped |
| 48 GB task after the cache job ended (chunk of 405) | 405 | 127 s |

Sequential reads run at 0.88 GB/s from `/slurm-databases` and 1.2 GB/s from local `/scratch`.

What these numbers show:

- **Cost is one scan of nt per blastn call, plus ~0.1 s per read (wall, 12 threads).**
  Cold, the scan is I/O-bound: ~1.5 of 12 cores are busy, reading 681 GB at ~0.45 GB/s.
  With nt in the page cache it takes ~130 s. Reads cost about 1.2 core-s each after that.
- **Why every chunk was cold before.** Slurm charges page cache to the job that
  first reads a page (`ConstrainRamSpace=yes`). A 48–64 GB task cannot hold nt,
  so it evicts nt while scanning it. An earlier 48 GB test sat at that limit.
- **Page cache fixes it.** Pages charged to another cgroup, even one that has
  ended, are served to a small task without charging it. The 405-read chunk ran in
  127 s at `--mem=48G` right after the bench job ended.
  `05_nt_cache.sbatch` makes this deliberate: it asks for 760 GB, reads nt once
  (~15–25 min), and stays alive until the BLAST rounds are over.
- **A node-local copy of nt is not worth it.** Local disk is only ~1.4× faster
  than the shared FS. The copy costs the same one full read, plus 717 GB of scratch.
  Once cached, where the file lives no longer matters.
- **A reduced database is rejected** on fairness grounds. Restricting nt to
  Bacteria/Archaea/Viruses plus chosen eukaryotes takes away the true best hit of
  any read from an organism outside the list (an unexpected eukaryote, a divergent
  host region). The read would then be pushed onto its closest bacterial hit. With
  the genus rule ("G among the best hits", no identity floor), that can manufacture
  agreement. Keeping every eukaryote to stay fair would leave most of nt in place,
  so there would be little speed gain. With a warm cache, full nt fits well inside a day.
- **`-mt_mode 1` (split by query) is much slower.** Each thread scans nt on its own.
  The default mode is kept.

**Chosen design:**
- one query set of ≈118,000 distinct reads (7,656 units × ≤20 draws, deduplicated;
  the estimate comes from the 14 samples done)
- **chunks of 2,500 reads** → ≈48 chunks, each ≈6–7 min at 12 threads when warm
- array of 12-thread, 48 GB tasks with throttle 2–3, on one node that also runs the nt cache job

Estimated cost: ≈60 core-hours, i.e. ≈2–3 h of BLAST on 24–36 free cores, plus
~25 min to warm the cache. Chunk size trades the fixed ~130 s scan (~35% of a
2,500-read chunk) against array granularity and retry cost. 4,000 reads would save
about 1 h in total. 2,500 keeps a failed chunk cheap to rerun.

## Atlas v4

`atlas/make_atlas.py` (v4; built in `verification_v3/atlas_v4/`, moved to `atlas/` on 2026-09-30, replacing v3.1) is the v3 script with one change: a rule
detection counts only if its unit is **triple**-confirmed (`--confirmed-tiers`).
Relative abundances keep the v3 denominator.

Kept for transparency:
- `confirmation_<rank>_by_tissue.tsv`: every rule-detected taxon, counts by tier and legs
- `detections_<rank>_long.tsv`: every rule-detected (sample, taxon), with tier and legs
- new columns in `atlas_<rank>.tsv`: `n_detected_rule`, `n_double`, `n_single`, `n_blast_no_close_hit`

It refuses to run unless `confirmation_long.tsv` matches its md5 in `params.json`
and covers every rule detection. It writes only to `atlas/`.

Check: with every unit set to triple, v4 reproduces the current v3
`atlas_{genus,species}.tsv`, the relative-abundance matrices and `summary_counts.tsv`
byte for byte. The new columns are dropped for that comparison. v4 has not been run
on real confirmation data.

## Decisions of 2026-09-28, applied in `06_combine.py`

1. **Species rank: Kaiju may confirm at genus level.** Protein-level Kaiju rarely
   resolves reads to species: in the test sample, 4 of 7 species units lacked
   only Kaiju's species-level reads. So a species unit's Kaiju leg also counts as
   confirmed when, among the same reads, Kaiju agrees on the species' **genus**.
   The thresholds are unchanged: at least 5 agreeing reads and at least 50% of
   genus-resolved calls. Kraken2 and BLAST must still agree at **species** rank
   (BLAST ≥ 97% identity, ≥ 80% of the read aligned).
   - `kaiju_status = confirmed_at_genus` and `kaiju_level = genus` mark these units.
   - `kaiju_genus_resolved` and `kaiju_genus_agree` give the counts.
2. **Genus rank: BLAST agreement needs ≥ 90% identity.** A read agrees only when a
   best hit lies inside the unit taxon **and** is at least 90% identical
   (`--genus-close-pident`). The same applies to the merged Arcobacteraceae entry.
   Taxa whose genomes are missing from nt then end as `no_close_hit`, which is
   recorded and never counted as confirmation. Example: *Poseidonibacter* at about 89%.

## Renamed taxa (2026-09-29, after the first full run)

The Kraken2 DB (2025-04) and the current NCBI taxonomy (taxdump 2026-09-28) name
some taxa differently. All legs are compared by taxid, so a rename that keeps
the taxid is harmless at **species** rank (*Moraxella osloensis* = *Faucicola
osloensis*, taxid 34062; merged ids go through `merged.dmp`, e.g. *Psychrobacter*
sp. WB2 -> *P. maritimus*). At **genus** rank it was not: NCBI moved
*M. osloensis* out of *Moraxella* into *Faucicola*, so Kaiju and BLAST, which
report *Faucicola*, were counted as disagreeing with Kraken2's *Moraxella* (37
units, mantle core genus in v3.1), although BLAST matched at 99.3%.

Fix in `06_combine.py`: a genus (or merged family) unit also accepts the
current genus of the species in its Kraken2 clade that NCBI has moved, when those
species hold >= 5% of the unit's reads (`also_accepted` column; e.g. 32
*Psychromonas* reads inside *Pseudoalteromonas* do not qualify). Scan of all 563 samples: 4 genera have >= 5% of their
reads in species NCBI has moved (*Moraxella* -> *Faucicola* 24%, *Aquicoccus* ->
*Aliiphycobium* 100%, *Thalassolituus* -> *Venatoribacter* 16%, *Coprococcus*).
The atlas shows current NCBI names (`kraken_db_name` keeps the Kraken2 name);
flags are assigned on the Kraken2 name before the relabel.

## Kaiju's own detections and atlas v5 (added 2026-10-05)

**Why.** Kaiju searches protein and finds organisms that Kraken2 misses. The units
above start from Kraken2, so whatever only Kaiju found was never tested and never
reached the atlas. Decisions of 2026-10-05:
- Kraken2 and Kaiju are combined at read level, the classic approach
- nothing is gated on confirmation
- the three-method checks and BLAST are evidence shown beside each record ("hybrid
  view": Kraken2 + Kaiju detect, BLAST approves)

**Kaiju units** (`01b_kaiju_units.py`). The atlas rule applied to Kaiju's own
per-read calls (`kaiju/<S>.kaiju.C.tsv.gz`):
- each call is resolved through the shared taxdump; taxa are matched by taxid,
  never by name, because the two databases name some taxa differently
- only Bacteria, Archaea and Viruses count. nr_euk holds eukaryotes, and unremoved
  cockle reads land there (7.96 M reads, excluded); Kraken2 excludes human the same way
- Arcobacteraceae is merged as in the atlas
- a read counts for its species only if it also counts for a genus. The
  denominator is genus-resolved reads, so a genus-less NCBI placeholder ("X
  bacterium", "Circular genetic element sp.") would exceed 100%
- the rule is >= 10 reads and >= 1% of Kaiju's genus-resolved microbial reads

Result: 4,268 genus and 2,241 species Kaiju units. Kaiju-only units (not Kraken2
units in that sample): 2,242 genus and 1,840 species, in 559 samples.

**Three legs for Kaiju-only units.** These mirror the Kraken2 units:
- Kaiju is the detection
- Kraken2 is rerun with `--output`, with a byte-identical report, and its call is
  read for every unit read (`02k_kaiju_draw.sbatch`)
- BLAST searches <= 20 of the unit's reads against nt (`04k_blast_prep.py`,
  `05_blast.sbatch BLAST_SET=blast_kaiju`)

`06k_combine_kaiju.py` judges them with the thresholds of `06_combine.py`; output
is in `confirmation_kaiju/`. Kraken2 is mostly `insufficient` on these reads: it
left them unclassified, which is why only Kaiju found them. BLAST mostly finds
`no_hit`: nt lacks close genomes for most of them. Neither is evidence against a
taxon.

| rank | triple | double | single |
|---|---|---|---|
| genus (2,242) | 161 | 419 | 1,662 |
| species (1,840) | 5 | 111 | 1,724 |

**What BLAST hits are** (`07_blast_hit_groups.py` -> `tables/blast_hit_groups_by_genus.tsv`).
Per genus and per round, the reads with a hit are grouped by the kind of organism
they hit. Kaiju-only *Streptococcus* hits are 83% animal and *Marinifilum* 98%,
mostly trematodes (*Himasthla* is a cockle parasite) at a median of about 86%
identity. That is parasite or host DNA placed on a bacterial protein. Kaiju-only
*Kistimonas*, *Spirochaeta* and *Treponema* hit bacteria (84-99%). The atlas
flags `animal_dna` where >= 20 reads have a hit and >= 50% of them are animal.

**Read-level merge** (`01c_kaiju_extra.py` -> `units/kaiju_extra_counts.tsv`).
Every read keeps Kraken2's call; a read Kraken2 left unclassified takes Kaiju's
call. Gate: Kraken2's full per-read calls (`kaiju_draw/<S>.k2calls.tsv.gz`, from
the reruns) must equal each report's classified count.
- Kaiju adds 202.5 M read pairs. Native samples get 37.0 M against 18.5 M
  Kraken2-classified; WGA samples get most of the rest.
- In WGA, most of the added reads are circular ssDNA viruses (CRESS-DNA,
  Microviridae, "Circular genetic element"), the classic phi29 amplification bias.
  The atlas flags them `wga_ssdna_virus`.

**Kaiju host noise** (`08_kaiju_noise_floor.sbatch`, `09_kaiju_host_noise.py`).
Kaiju was run on pure cockle DNA:

| set | Kaiju microbial calls |
|---|---|
| 2.2 M escaped reads | 5.24% |
| simulated reads | 0.18% |
| assembly fragments | 0.07% |

- Kraken2 gives 0.0086% at confidence 0.05.
- In native samples, Kaiju's added reads are a median 1.6% of reads, below the escaped-read worst case in 82% of samples.
- Genus by genus: Kaiju calls 4.7% of pure cockle reads *Streptococcus* (*S. dysgalactiae*); the samples hold about 2% of that worst case.
- 184 genera are `compatible_with_host_noise`. Their Kaiju extra reads are removed from the atlas counts, and Kaiju alone cannot detect them.

**Atlas v5** (`atlas/make_atlas.py`, `atlas/README.md`):
- Detection is the union: Kraken2's rule on its counts, OR Kaiju's rule on its counts (not for host-noise genera), OR the merged counts. None of v4's detections is lost.
- Abundance is merged reads over merged genus-resolved reads.
- Every record carries `detected_by`, `evidence_tier`, `blast_approved` and `blast_contradicts`, and the atlas tables give `prevalence_blast_approved` beside the full prevalence (hybrid view: Kraken2 + Kaiju detect, BLAST approves).
- History of the design on 2026-10-05: a merged-scale-only rule lost 41% of v4's confirmed genus detections to the larger denominator. That is why the rule is the union, and why host-noise reads are removed.

## Sample rename (2026-10-13)

`BNg14` is now `ENCE16_BNg14` (provider correction). Its files and sample keys were
renamed, and the units and both confirmation tables were regenerated from them.
Every count, verdict and tier is identical. The `*_top_other` text columns now break
ties by name (`top2()` in `06_combine.py` / `06k_combine_kaiju.py`). Before, Python's
per-run hash order decided which of two equally frequent labels was printed, so
that column could differ between runs. Two consecutive runs are now byte-identical.

