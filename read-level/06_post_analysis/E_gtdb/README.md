# E. GTDB rescue and naming (T8)

Does Kraken 2 standard-16 miss microbial reads that a GTDB database would classify, and how do the atlas genera
map to GTDB names?

## What was done

1. **Gate** (`01_gate.py`, `02_gate_checks.py`): for all 563 samples, the share of microbial reads (Kaiju genus
   calls outside the 184 host-noise genera) that standard-16 leaves unclassified, with the Kaiju host floor
   checked in-sample and held out (`gate/`).
2. **Database**: the prebuilt GTDB r226 Kraken 2 index (`k2_gtdb_genome_reps_20250609` in the Kraken 2 index
   collection, 645 GB; stored as `db/k2_gtdb_r226_20250609`) and the GTDB 226.0 metadata, md5-verified
   (`03`–`05_*.sbatch`). Not in the repository.
3. **Rescue** (`07_classify.sbatch`, `08_rescue_counts.py`, `09_delta_atlas.py`): all 1.44 billion refined pairs
   classified with GTDB at confidence 0.05 and merged per read (standard-16 first, then GTDB, then Kaiju). The
   atlas rule was applied under five variants:

| variant | genus counts |
|---|---|
| V0 | standard-16 only |
| V1 | standard-16 + GTDB rescue, one rule on the merged counts |
| V1u | V0 rule or V1 rule |
| V5u | atlas v5 (standard-16, Kaiju and merged rules) |
| V5Gu | v5 with the GTDB rescue before Kaiju |

   A rescued genus is promoted only if it recurs (≥ 3 samples, ≥ 2 sites) at more than 10× its rate in the
   pure-cockle controls (2 M assembly fragments, 2.2 M escaped host pairs).
4. **Naming** (`06_naming.py`, `06b_arco.py`): the 330 atlas genera mapped to GTDB r226 by species-cluster
   majority vote, each mapping classed as one-to-one, split, merged, renamed or suffixed (`naming/`).

## Results

- **Gate.** Standard-16 leaves 96.6% of refined pairs unclassified, mostly cockle DNA. Of the bacterial and
  archaeal reads it misses 57% pooled and 76% median per sample, so the rescue was run.
- **Rescue.** GTDB assigns 45 M unclassified pairs to a genus, 26 M of them beyond atlas v5. In foot the
  denominator rises 3.4×. Under a single merged rule that costs 1,428 foot detections (*Vibrio* 295 → 201); the
  union rules lose none. Healthy foot (n = 438), detections (`rescue/rescue_summary_by_group.tsv`):

| variant | all genera | without the 34 contamination-flagged genera |
|---|---|---|
| V0 | 3,617 | 3,130 |
| V1 | 5,330 | – |
| V1u | 6,758 | 6,215 |
| V5u (= atlas) | 5,226 | 4,716 |
| V5Gu | 5,910 | 5,388 |

  The core and common genera do not change. 122 new foot genera pass the recurrence test; none has BLAST
  support and some are soil or gut genera, so they are candidates only.
- **Negative control.** GTDB classifies 2.17% of the cockle fragments and 1.95% of escaped host pairs
  (0.28–0.29% at genus rank), against 0.005–0.009% for standard-16. The GTDB rescue reads of the 252 genera
  that fail the host-noise test are removed (`rescue/gtdb_host_noise_genera.tsv`); 37 of them occur in the atlas
  groups (`gtdb_host_noise_genus` in `atlas_genus_delta_gtdb_rescue.tsv`).
- **Naming.** Of the 330 atlas genera, 133 map one-to-one to GTDB (`naming/mapping_class_summary.tsv`); the
  others are split, merged, renamed or take a suffix (*Pseudomonas* → Pseudomonas_E). NCBI *Arcobacter* spreads
  over more than 20 GTDB genera, so the atlas's family-level Arcobacteraceae entry stands.

`atlas_genus_gtdb.tsv` is the atlas genus table with GTDB columns; `atlas_genus_delta_gtdb_rescue.tsv` gives
every group × genus under the five variants.
