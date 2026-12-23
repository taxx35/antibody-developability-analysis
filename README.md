# Sequence descriptors and experimental antibody developability

[![Tests](https://github.com/taxx35/antibody-developability-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/taxx35/antibody-developability-analysis/actions/workflows/tests.yml) [![15 passed](https://img.shields.io/badge/CI%20tests-15%20passed-brightgreen)](https://github.com/taxx35/antibody-developability-analysis/actions/runs/48500769575) [![Licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

[Research example report](examples/research-report.md) · [Printable HTML report](examples/research-report.html)

An analysis of experimental antibody developability across the Jain clinical-stage panels (2017, 2023) and a separately characterised panel of 43 IgGs (2024). The study examines assay relationships, evaluates physicochemical sequence descriptors across 23 endpoints and assesses cross-study transfer.

| Analysis | Principal finding |
|---|---|
| Assay dimensionality | Participation ratio 4.76 across 12 assays (137 antibodies) |
| Sequence modelling | Median ridge improvement over the best training-selected single descriptor: +0.055 in CDR-grouped validation |
| Sequence-aware validation | Mean median nearest-training CDR identity: 0.613 random, 0.583 grouped; median random-minus-grouped ridge ρ: +0.004 |
| External transfer | Fv pI predicts heparin retention ranks with ρ = 0.742 in 43 IgGs |

## Assay relationships

The twelve 2017 assays have a participation ratio of 4.76 (95% bootstrap interval 4.06–5.22). HIC and SMAC correlate strongly (ρ = 0.855), as do BVP and ELISA (ρ = 0.858). HEK titre, Fab melting temperature and SAS slope are poorly recovered from the other assays.

![Assay relationships](figures/01_assay_correlations.png)

*Spearman correlations for 137 antibodies, clustered by absolute correlation. Values of each assay were oriented so that larger measured values represent less favourable properties. The participation ratio describes effective statistical dimensionality.*

## Sequence-based modelling

Fifteen descriptors cover two-chain Fv pI, charge at pH 7.4, heavy–light charge product, IMGT CDR composition and length. Four models use matched folds: Fv pI, a training-selected single descriptor, ridge and random forest. Ridge tuning and percentile calibration of single descriptors use training samples only.

![Matched models](figures/02_matched_predictors.png)

*Best single is the descriptor with the largest absolute training-fold Spearman correlation. Points show repeat-averaged out-of-fold ranks under CDR-cluster validation; 95% cluster-bootstrap intervals are shown for ridge.*

Median ridge improvement over the best single descriptor is +0.054 under random validation, +0.055 for CDR-cluster validation and +0.055 for held-out VH families. Many paired intervals include zero.

## Sequence-aware validation

Ten repeated random and CDR-cluster five-fold splits use the same antibodies. The mean fraction of test antibodies with nearest-training CDR identity ≥ 0.60 drops from 0.593 to 0.398. Grouped splitting reduces sequence overlap, while the median random-minus-grouped ridge correlation is +0.004. Four assay-specific intervals exclude zero, with effects in both directions.

![Random versus grouped validation](figures/03_random_vs_grouped.png)

*Paired random-minus-CDR-grouped ridge Spearman correlations across 23 assays (median +0.004), with 95% cluster-bootstrap intervals over fixed predictions.*

## External transfer

The 43-IgG panel was selected for sequence and physicochemical diversity. Heparin retention ranks transfer most clearly: Fv pI ρ = 0.742 (95% antibody-bootstrap interval 0.507–0.892), and all four heparin models have intervals above zero. Among the other 20 model/assay combinations, only HIC ridge has an interval above zero (ρ = 0.454, 0.174–0.672).

![Cross-study transfer](figures/04_cross_study_transfer.png)

*Spearman correlations in the selected 2024 panel, with 95% antibody-bootstrap intervals. Assays are matched by nominal readout; protocols and construct formats differ between studies.*

[Methods and limitations](METHODS.md) describes the cohort selection, grouping procedure and uncertainty calculations. The models estimate experimental assay readouts.

## Reproduction

```bash
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python -m pytest -q tests
```

[Full reproduction](REPRODUCTION.md) includes source acquisition and the separate [numbering environment](NUMBERING.md). [Data sources](DATA_SOURCES.md) describes the original measurements.

## Reuse boundary

The retrospective analyses use published assay panels subject to source-specific terms. This research summary does not establish commercial rights to the source measurements. Any paid assessment must use separately approved data or synthetic examples.

## Licence

Original code and associated documentation are licensed under [MIT](LICENSE). External materials are subject to their respective [data licences](DATA_LICENSES.md).
