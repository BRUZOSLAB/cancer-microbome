# Batch confounding (2026-08-31)

Is sequencing batch confounded with disease status, and does it drive the microbial readout? Run on the first
CaMi results (run 1, before refinement) of all 563 samples.

Batch identity is the read group in each submitted BAM header (`ID:<FLOWCELL>.<LANE>`), because the lane and
flowcell columns of the ENA metadata are empty. `batch.tsv` (no header: run, sample, flowcell, lane) lists it
for 563 samples: 73 flowcells and 103 flowcell-lane combinations. The later
`../../01_data_preparation/manifests/flowcell_map.tsv` covers the same, with read shares per lane.

## Files

| file | content |
|---|---|
| `qc_report.sh` | cohort QC: BAM-to-FASTQ read loss, signal against the false-positive floor, pairs available |
| `snapshot.sh` | all numbers of a progress update in one pass |
| `batch_confounding.py` → `batch_report.txt` | the confounding test |
| `batch_sensitive_taxa.py` → `batch_sensitive_taxa.tsv` | per-genus flowcell effect, healthy samples only |

## Result

Confounding needs both legs: batch associated with disease, and batch associated with the microbial readout.

| test | result |
|---|---|
| batch and disease status (Cramér's V, permutation) | V = 0.932, p = 5e-05; 4 of 69 flowcells hold both diseased and healthy samples |
| batch and microbial readout, healthy samples only (Kruskal-Wallis, 434 samples, 20 flowcells with n ≥ 5) | H = 104.5, p = 8e-14; median bacterial share of non-host reads 0.081% to 1.79% across flowcells (22×) |
| tumor and host of a pair on the same flowcell | 3 of 16 pairs (tiers 1-2), 8 of 34 (all tiers) |
| genera (prevalence ≥ 50%) that vary by flowcell, BH q < 0.05 | 66 of 69 |

Leg B is measured on healthy animals only, so it is a technical effect. Because tumor and host of most pairs
sit on different flowcells, flowcell had to be handled explicitly in every later comparison.
