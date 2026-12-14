# D. Tumor burden (T6)

Cancer-cell fraction of the 61 tumor and 40 host-tissue samples, as an exposure for dose-response analyses.

## Inputs

- **Published values.** Bruzos et al. 2023 (Nature Cancer), Supplementary Tables 2, 5 and 10: tumor purity
  (% neoplastic hemocytes by cytology) for 44 of 61 tumors, nuclear lineage (CedBTN1/2) for 51, histotype for
  all 61, nothing for host tissues. The tables are not redistributed here; `01_join_published.py` reads them
  as `published/SuppTable{2,5,10}.tsv`, exported from the journal's supplementary files.
- **WGS.** 19 × 1 Mb windows (one per chromosome) range-fetched from the ENA-submitted BAMs (cockle V1.2) of
  140 samples: the 101 tumor and host samples, 33 healthy native foot samples (3 per country) and 6 healthy WGA
  hemolymph samples (`fetch_count.sh`: `samtools view -X`, `samtools mpileup` MAPQ ≥ 20, BQ ≥ 20;
  `pileup_counts.py`). Sample and region lists are in `meta/`.

## Method (`03_estimate.py`, `04_assemble.py`)

- **Lineage panel.** Alleles at VAF ≥ 0.15 in every high-purity tumor of a lineage, < 2% in the other lineage
  and absent from all healthy samples: 23,534 CedBTN1 and 21,901 CedBTN2 sites. Cancer-DNA fraction
  F = Σalt / Σ(depth × mean tumor VAF), corrected for the host-genotype floor measured on healthy samples
  (leave-one-out; 1.4% and 1.1%). Confidence intervals: 100-kb block bootstrap plus the floor SD.
- **Paired check.** For the 38 pairs, host-only alleles at lineage-fixed sites give (1 − F_tumor)/(1 − F_host),
  independent of the panel.
- **Calibration to cytology.** A logit shift between WGS F and published purity on 31 tumors: k = 0.63
  (95% CI 0.41–0.96), r = 0.70.
- **Primary burden** (`burden_estimates.tsv`, 101 rows): published cytology for the 44 tumors that have it;
  the calibrated WGS estimate for the other 17; the WGS cancer-DNA fraction for host tissues.

## Results (`burden_summary.txt`, `burden_figure.png`)

- Tumors (n = 61): median 0.65 (IQR 0.34–0.95); native 0.90, WGA 0.41.
- Host tissues (n = 40): median 7.1% cancer DNA (IQR 1.9–22.6%, range 0–75.5%); detected in 30 of 40.
  Adductor muscle (native, n = 10) median 35.5%; foot (native, n = 16) 9.5%; mantle 2.6–2.9%.
- Lineage calls agree with the published lineage in 51/51 and with histotype in 61/61; the 10 tumors without a
  published lineage are assigned in `burden_summary.txt`. Host adductor EUCE18_1024A carries 7.5% CedBTN2,
  absent from its CedBTN1 tumor; this needs checking.
- Panel and paired check agree (r = 0.89, median difference −0.02); four tumors differ by more than 0.15
  (`estimator_disagreement`).

Cytology and WGS are different scales (k = 0.63, wide scatter), so a regression on burden must state which
column it uses.
