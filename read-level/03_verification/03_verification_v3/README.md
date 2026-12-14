# Verification v3: triple confirmation (2026-09-28 to 2026-10-13)

Every taxon detected in every sample is checked by three independent methods on the same reads:
Kraken 2 (the detection), Kaiju (protein level, independent database) and BLAST nt (≤ 20 reads per
unit). Detections that only Kaiju makes get the same three legs, with Kaiju as the detection.

- [`METHODS.md`](METHODS.md): units, the rules of each leg, tiers, completeness gates, BLAST engineering,
  renamed taxa, Kaiju-only units, Kaiju's noise floor and the read-level merge used by atlas v5.
- [`RUNBOOK.md`](RUNBOOK.md): the commands, in order, with resume and failure handling.
- `scripts/`: all scripts. Put them in `$COCKLE_ROOT/verification_v3/scripts/` before running
  (see [`../README.md`](../README.md#running-the-scripts)).

## Results

**Kraken 2 units** (`confirmation/summary.tsv`, full table `confirmation/confirmation_long.tsv`; 563
samples, 129,653 BLAST queries):

| rank | units | triple | double | single |
|---|---|---|---|---|
| genus | 4,619 | 3,687 | 411 | 521 |
| species | 3,037 | 1,637 | 897 | 503 |

**Kaiju-only units** (`confirmation_kaiju/`):

| rank | units | triple | double | single |
|---|---|---|---|---|
| genus | 2,242 | 161 | 419 | 1,662 |
| species | 1,840 | 5 | 111 | 1,724 |

Kraken 2 mostly cannot resolve the reads of Kaiju-only units (it left them unclassified), and BLAST
mostly finds no hit because nt lacks close genomes; neither counts against a taxon.

**Kaiju noise on pure cockle DNA** (`tables/kaiju_noise_floor.tsv`): 5.24% of escaped cockle reads,
0.18% of simulated reads and 0.07% of assembly fragments get a microbial call, against 0.0086% for
Kraken 2 at confidence 0.05. 184 genera are compatible with Kaiju host noise
(`tables/kaiju_genera_vs_host_noise.tsv`); their Kaiju-added reads are not counted in the atlas.

**BLAST hit groups** (`tables/blast_hit_groups_by_genus.tsv`): what the hits of each genus are. Kaiju-only
*Streptococcus* and *Marinifilum* reads mostly hit animals (largely trematodes), so they are flagged
`animal_dna` in the atlas.

`bench/bench.tsv` holds the BLAST benchmark behind the chunk size and page-cache design.
