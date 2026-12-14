# cancer-microbome

Analysis of the microbial DNA found in whole-genome sequencing of the common cockle,
*Cerastoderma edule*, and how it relates to disseminated neoplasia (a transmissible cancer).

Data: ENA study [PRJEB58149](https://www.ebi.ac.uk/ena/browser/view/PRJEB58149), 563 sequencing runs
from healthy and diseased cockles collected across Europe and North Africa.

## Project phases

| phase | folder | status | content |
|---|---|---|---|
| 1. Read level | [`read-level/`](read-level/) | complete | Read-level taxonomic profiling of the microbial fraction, confirmation, the healthy-cockle atlas, and the tumor-vs-host analyses |
| 2. Metagenome assembly | not yet in this repo | in progress | Assembly and genome-resolved analysis |

## Pipeline

The read-level profiles were produced with **CaMi**, a Nextflow pipeline that separates the microbial
reads from the host reads and classifies them:
[github.com/alihkz94/CaMi](https://github.com/alihkz94/CaMi). The pipeline code is maintained in that
repository and is not copied here. This repository holds what came after the pipeline: refinement,
verification, the atlas, the downstream analyses, and the figures.

## Layout

```
read-level/
  config/                    paths used by every script (edit once)
  01_data_preparation/       sample renames, metadata corrections, results merge
  02_refinement/             second host screen, re-trim, confidence choice, false-positive floor
  03_verification/           read-level checks, BLAST and Kaiju confirmation, atlas validation
  04_atlas/                  healthy-cockle atlas: tables and figures
  05_early_qc_and_reports/   batch-confounding QC, early report figures
  06_post_analysis/          statistics, controls, contamination, tumor burden, batch, figures
```

Each folder has a README with the purpose, inputs, outputs, and how to run each script.

## Requirements

Linux with Slurm, conda (`cancer` environment), and the databases listed in
[`read-level/README.md`](read-level/README.md#software-and-databases). Raw reads come from ENA, and
large intermediate files are not part of this repository.

## License

[MIT](LICENSE)
