# K. More sensitive BLAST for six unconfirmed foot genera

Six genera detected in many healthy foot samples were never BLAST-approved with megablast: *Spirochaeta*,
*Treponema*, *Deinococcus*, *Paraclostridium*, *Clostridium* and *Colwellia*. Does the more sensitive
`blastn -task blastn` confirm them?

## What was done

- `01_prep.py`: the exact reads already searched with megablast in `03_verification` (Kraken 2 units and
  Kaiju-only units) for every healthy-foot detection of the six genera (`queries.tsv`); `01b_pilot.py` drew a
  5-detection-per-genus pilot (`pilot/`).
- `02_blastn.sbatch`: `blastn -task blastn` of each query chunk against nt (same database and settings as
  verification v3 otherwise).
- `03_score.py`: scoring with the rules of `verification_v3/scripts/06_combine.py`. Run on the original
  megablast hits, it reproduces every original read category; then it scores the blastn hits.

## Result (`summary_megablast_vs_blastn.tsv`)

| genus | detections | with BLAST reads | confirmed (megablast) | confirmed (blastn) | reads with a hit, megablast → blastn |
|---|---|---|---|---|---|
| *Clostridium* | 70 | 50 | 0 | 0 | 183 → 732 |
| *Colwellia* | 55 | 43 | 10 | 7 | 383 → 750 |
| *Deinococcus* | 83 | 83 | 0 | 0 | 12 → 1,047 |
| *Paraclostridium* | 71 | 71 | 0 | 0 | 12 → 91 |
| *Spirochaeta* | 98 | 72 | 0 | 0 | 136 → 999 |
| *Treponema* | 96 | 59 | 0 | 0 | 89 → 764 |

blastn finds hits for many more reads, but almost none agree with the genus, so no new detection is confirmed.
The reads have no close relative in nt: absence of BLAST support stays uninformative for these genera, as
`../../04_atlas/README.md` states.

Per-read and per-unit comparisons: `reads_megablast_vs_blastn.tsv`, `units_megablast_vs_blastn.tsv`. The
query FASTA chunks and blastn output are not in the repository.
