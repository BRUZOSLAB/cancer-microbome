# A. Depth, clustering, paired test on all pairs, power

## What was done

| task | script | output |
|---|---|---|
| counts for all 563 samples, defined as in the atlas | `01_build_counts.py` | `data/` (not in the repository; rebuilt by the script) |
| T1 depth: distribution, and a depth-matched (rarefied) atlas | `02_depth.py`, `02b_depth_figure.py` | `T1_depth/` |
| T3 site clustering: ICC, design effect and cluster-bootstrap intervals | `04_cluster.py` | `T3_clustering/` |
| paired tumor vs host test, all 38 pairs, tiers as sensitivity rows | `03_paired.py`, `08_prep_groups.py` | `paired_all_tiers/` |
| T7 CLR standard deviations and power by simulation | `05_power.py` | `T7_power/` |
| prevalence-cutoff sensitivity of the paired test | `06_prevalence_sensitivity.py`, `07_prevalence_evaluate.py` | `prevalence_sensitivity/` |

`common.py` holds the shared helpers (numpy only). `run.sh` is the sbatch wrapper
(`sbatch scripts/run.sh scripts/<step>.py`); `run_prev_slurm101.sbatch` ran the prevalence steps on another
node while slurm-406 was drained.

## Results

- **Depth (T1).** N (genus-resolved microbial reads) was derived for all 563 samples and reproduces
  `atlas/tables/samples.tsv` with no mismatch. Rarefied to N = 295, 669 and 1,000 (500 iterations), the genus
  ranking is stable: Spearman 0.85 at 295 and 0.97 at 669 and 1,000; 9–10 of the top 10 are shared.
  *Cutibacterium* and *Staphylococcus* fall with depth (the shallow-library pattern of a contaminant);
  *Leclercia* does the reverse (`T1_depth/named_movers.tsv`, `ranking_stability_statement.md`).
- **Clustering (T3).** Foot, 118 genera with ≥ 5 detections: median ICC 0.118 between locations and 0.059
  between countries; median design effect 2.8 (location). Intervals that respect clustering are 1.4×
  (bootstrap) to 1.7× (design effect) wider than naive Wilson intervals. *Vibrio* in foot: ICC 0.298, design
  effect 5.6, effective n 78; prevalence interval 0.628–0.716 naive, 0.575–0.769 by site bootstrap
  (`T3_clustering/vibrio_foot_worked_example.md`).
- **Paired test, all 38 pairs.** The 17-pair row reproduces CaMi's `11_paired_test` exactly. Bracken genus,
  q < 0.05: 7 genera at n = 38, 7 at n = 22, 8 at n = 17, 0 at n = 9 (`summary_by_design.tsv`). Tier 4
  (16 pairs) compares native with WGA libraries, and 10 of its 15 genera change sign with the DNA prep
  (`tier4_prep_diagnostic_*.tsv`), so its pooled difference is not a disease effect.
- **Power (T7).** The natural-log CLR SDs that drive the tests are about 2 (paired difference 2.25 at
  n = 17, 3.38 at n = 38). Power was simulated for n = 9, 17, 22 and 38 pairs and for 10–40 healthy
  hemolymph samples (`power_table.tsv`, `haemolymph_nH_curve.tsv`).

## Caveats

1. Tier 4 mixes disease with library prep; tier 3 is WGA on both sides, which distorts abundance.
2. Every pair compares hemolymph (tumor) with a solid tissue (host), so every paired result is partly a
   tissue difference.
3. Adding tiers 3–4 raises the paired SD from 2.25 to 3.38; Kaiju-species hits rise from 53 to 736, mostly
   through tier-4 pairs.
4. The matched-depth atlas uses the Kraken 2 rule and the merged rule; the Kaiju-only part of the atlas rule
   cannot be subsampled on the same reads.
