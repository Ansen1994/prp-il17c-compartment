# Code and derived data for: IL-17C, not IL-17A/F, is the epidermis-restricted IL-17 driver in pityriasis rubra pilaris

This repository contains the analysis code and all derived result tables for the
manuscript *"IL-17C, not IL-17A/F, is the epidermis-restricted IL-17 driver in
pityriasis rubra pilaris: a compartment-resolved re-analysis of three PRP cohorts
and a cross-disease spatial atlas"* (Zhang H, Shi D).

No primary data are redistributed here. All datasets are public; accessions are
listed below and can be downloaded from NCBI GEO.

## Contents

```
code/R/          shared helper functions (data loaders, limma wrapper, plotting theme)
code/scripts/    one script per figure/table; numbered in execution order
config.yml       data paths and parameters
results/tables/  every derived table cited in the manuscript
figures/         the five main figures and two supporting figures (PNG)
```

## Data sources (download separately from NCBI GEO)

| Accession | Role in the study |
| --- | --- |
| GSE235570 | Discovery cohort: 92 epidermal/dermal samples, guselkumab trial + healthy controls |
| GSE209981 | Independent PRP cohort (71 samples), targeted panel |
| GSE264192 | GeoMx digital spatial profiling, 50 regions, before/after IL-1 blockade |
| GSE206391 | Visium atlas, 66 slices (psoriasis, lichen planus, atopic dermatitis) |
| GSE162183 | Whole-skin single-cell transcriptomes, detection-limit control |
| GSE262954 | Independent whole-skin PRP cohort used for the endotype check |

Place the downloaded files under `data/geo/<accession>/` as expected by
`config.yml`; the loaders in `code/R/prp_data.R` fail with an explicit message if
a file is missing.

## Reproducing the manuscript

Environment: R 4.4.2 with limma 3.62, WGCNA 1.74, GSVA 2.0, rhdf5 2.44, fgsea,
msigdbr, clusterProfiler; Python 3 for the two E-utilities scripts.

Scripts are numbered and each writes its own output into `results/tables/` and
`results/figures/`. The main sequence is:

| Script | Produces |
| --- | --- |
| `60`–`65` | cohort parsing, alignment, differential expression, cross-cohort concordance |
| `76` | WGCNA modules and module–trait correlations |
| `80`, `81` | main figures 1–3 panels |
| `89` | spatial PRP panels (Figure 4) |
| `102` | spatial compartment classification |
| `103` | compartment interaction test |
| `106` | IL-17 ligand family by compartment, within-compartment correlations |
| `109` | cross-disease compartment AUC (Figure 4c) |
| `110` | ligand abundance and detection (Figure 4d) |
| `112`, `117`, `123` | figure assembly (main figures) |
| `116` | cell-composition adjustment |
| `118` | permutation test of ligand selectivity |
| `119` | 69 assertions checking every number in the text against the result tables |
| `125`, `127`, `128` | IL17C-high/low endotype, external checks, transcription-factor sets |
| `126` | compartment-weighted drug-coverage model |
| `130`, `131` | PLOS-format manuscript build and Vancouver reference reformatting |

`scripts/119_verify_v2_numbers.R` is the integrity check for the whole
repository: it re-reads every table and fails loudly if any number in the
manuscript text no longer matches the data.

## Notes on interpretation

The manuscript reports several analyses that did not support the original
hypothesis (transcription-factor enrichment, a three-gene score, replication of
the endotype in GeoMx regions, a keratin-stress component). Those results are
included in the paper and in `results/tables/` unchanged; see `docs/17` in the
project workspace for the audit trail.

## Licence

- Code (`code/`, `config.yml`): MIT (see `LICENSE`).
- Derived tables and figures (`results/`, `figures/`): CC BY 4.0.

## Citation

If you use this code, please cite the manuscript above. A DOI for this
repository is minted via Zenodo; the DOI is also given in the manuscript's
"Code and data availability" statement.
