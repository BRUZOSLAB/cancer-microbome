# B. Negative controls: pure cockle DNA through the atlas rule (T2) and Kaiju's floor (T9)

Every microbial call on these inputs is false by construction:

| input | content |
|---|---|
| frags | 2,000,000 error-free 150 bp windows of the cockle assembly (V1.2) |
| escaped | 2,200,000 real read pairs (200,000 from each of 11 samples in 11 countries) that the first host screen let through and host_v2 removed |
| sim | 1,999,983 pairs simulated from host_v2 with 1% SNPs and 0.2% errors |

## What was done

1. `01_kraken_frags.sbatch`: Kraken 2 standard-16 per-read calls on frags at confidence 0.05 and 0.1 (the
   reports are byte-identical to the earlier calibration run). Per-read calls for escaped and sim, and Kaiju
   calls for all three, were reused from `03_verification` (`verification_v3/noise_kaiju`).
2. `02_sample_denominators.py`: host-read load and atlas denominators for all 563 samples (they match
   `atlas/tables/samples.tsv` in 462/462 rows).
3. `03_pseudo_samples.py`: pseudo-samples of pure cockle reads at each sample's host load, counted exactly as
   the atlas counts (clade reads, Homo excluded, Arcobacteraceae merged, ≥ 10 reads and ≥ 1%), under five
   rules: Kraken 2, Kaiju raw, Kaiju minus the 184 host-noise genera, merged, and the atlas v5 union.
   Designs: one pseudo-sample per sample (200 replicates), fixed loads 10^5–3×10^7, disjoint splits, and an
   H × N grid. Host load H is given as a worst case (every read left after host removal is host) and a
   calibrated case (1.9% of it, from four genera that are almost pure host noise).
4. `04_kaiju_calibration.py`: every Kaiju-only genus, species and phylum of the cohort against Kaiju's
   pure-cockle floor.
5. `05_figure.py`: `figures/pure_cockle_atlas_control.{png,pdf}`.

## Floor (`tables/floor_table.tsv`)

| input | classifier | conf | microbial calls | microbial % |
|---|---|---|---|---|
| frags | Kraken 2 | 0.05 | 107 | 0.0054 |
| escaped | Kraken 2 | 0.05 | 204 | 0.0093 |
| sim | Kraken 2 | 0.05 | 61 | 0.0031 |
| frags | Kaiju | – | 1,421 | 0.071 |
| escaped | Kaiju | – | 115,184 | 5.24 |
| sim | Kaiju | – | 3,524 | 0.18 |

## Results

- **Calibrated load.** False genus detections occur in at most 0.48% of foot samples (escaped input,
  *Pseudoxanthomonas*) at confidence 0.05.
- **Worst-case load.** 56–73% of foot samples would carry at least one false detection, but the atlas
  contradicts it: the genera this case predicts most often (*Pseudoxanthomonas* 42%, *Obesumbacterium* 17%,
  *Microbispora* 16%, *Methanosarcina* 11%) are detected in no atlas sample.
- **Named genera** (`tables/named_genera.tsv`). Pure cockle DNA gives 0 Kraken 2 reads of *Leclercia*,
  *Renibacterium*, *Cutibacterium*, *Corynebacterium*, *Staphylococcus* and *Streptococcus*, so host DNA
  cannot explain them. *Vibrio* gets 2 Kraken 2 reads (at most 0.84% false detections in foot, against a real
  prevalence of 67%). Kaiju calls many cockle reads *Streptococcus* (102,898) and *Vibrio* (3,439); the atlas
  drops these Kaiju calls.
- **Kaiju (T9).** On escaped reads Kaiju's floor is 5.24% microbial, about 600× Kraken 2's. Removing the 184
  host-noise genera lowers it to 0.0021%. Whole-sample signal-to-noise (worst case): Kraken 2 median 31.5×
  (93% of samples above 5×); Kaiju as run 0.31×; Kaiju minus the noise genera 411×.
- Of the Kaiju-only genera, 7 are at or below the floor and 5 within 10× of it; the atlas already excludes all
  of them. *Campylobacter* (frags and sim only) and the CPR phyla (no control read) are flagged as
  uncalibrated in `kaiju_only_taxa_calibration.tsv` and `kaiju_phylum_calibration.tsv`.
