# Sequence descriptors and experimental antibody developability

This analysis asks which experimental antibody properties are related, which can be recovered from interpretable sequence features, and whether those relationships transfer between campaigns. It uses the clinical-stage panels compiled by Jain et al. (2017, 2023) and a separately selected 43-IgG panel from a hen egg lysozyme campaign (2024). Clinical status is not a prediction target.

## Assay relationships

The twelve 2017 assays for 137 antibodies have a participation ratio of 4.76 (95% bootstrap interval 4.06–5.22). HIC and SMAC correlate strongly (ρ = 0.855), as do BVP and ELISA (ρ = 0.858). HEK titer, Fab melting temperature and SAS slope are poorly recovered from the other assays. Effective dimensionality is a statistical property of this dataset; it does not identify five independent biological mechanisms.

![Assay relationships](figures/01_assay_correlations.png)

## Sequence-based modelling

Fifteen features include two-chain Fv pI, charge at pH 7.4, the product of heavy and light chain charge, IMGT CDR composition and length. Models compare fixed pI, training-selected single descriptors, ridge and a small random forest on the same folds. Single-feature values are converted to signed empirical training percentiles before pooling predictions. Ridge selects its penalty within training folds, with inner group separation for CDR-cluster and VH-family partitions.

![Matched models](figures/02_matched_predictors.png)

Across 23 assays, the median ridge improvement over the training-selected single feature is +0.054 under random validation, +0.055 for CDR-cluster validation and +0.055 for held-out VH families. Ridge is not a universal improvement; many intervals include zero. HEK titer, SAS and 2017 Tm remain poorly recovered.

## Sequence-aware validation

Ten repeated random and CDR-cluster five-fold splits use the same measured antibodies. Mean median nearest-training CDR identity falls from 0.613 (random) to 0.583 (grouped); the mean fraction at or above 0.60 falls from 0.593 to 0.398. Grouping therefore reduces sequence similarity without eliminating it. The median random-minus-grouped ridge ρ is +0.004; the interval excludes zero for four assays under CDR-cluster resampling, with mixed signs. The data do not support a systematic random-split advantage.

![Random versus grouped validation](figures/03_random_vs_grouped.png)

The average-linkage cutoff is on cluster-level distances, not strict pairwise exclusion. Identity is the global-alignment match fraction of the six concatenated CDR strings including the five separating characters. The CDR-cluster bootstrap resamples groups of fixed predictions (no model refitting); it is a sensitivity analysis, not a full training uncertainty interval.

## External transfer

The 2024 panel was selected for diversity of sequence and assay properties from 334 early discovery clones; 41 were chosen and two framework variants added. These were produced as CHO IgGs. They do not represent a random sample of therapeutic antibodies.

Heparin retention ranking transfers most clearly: Fv pI ρ = 0.742 (95% antibody-bootstrap interval 0.507–0.892), and all four heparin models have intervals above zero. Of the other 20 model/assay combinations, only HIC ridge has an interval above zero (ρ = 0.454, 0.174–0.672). The panel contains no identical heavy or light chain shared with the training panels. Assay definitions and format vary between studies; the rank transfer does not establish assay equivalence, PK prediction, or applicability to clinical manufacturing decisions.

![Cross-study transfer](figures/04_cross_study_transfer.png)

## Reproduce

    python -m venv .venv
    .venv/bin/pip install -r requirements.txt
    .venv/bin/python -m pytest -q tests

For full reproduction, first install the separate numbering environment as described in [NUMBERING.md](NUMBERING.md), then run:

    PYTHON=.venv/bin/python NUMBERING_PYTHON=.numbering/bin/python bash scripts/reproduce.sh

See [NUMBERING.md](NUMBERING.md) for the separate ANARCI/HMMER installation and pinned database. See [METHODS.md](METHODS.md) for measurements, validation and limitations, [DATA_SOURCES.md](DATA_SOURCES.md) for source acquisition and [REPRODUCTION.md](REPRODUCTION.md) for validation details. Raw or antibody-level data are acquired from source rather than distributed.

Run full reproduction in a separate local checkout. It generates detailed outputs that are not included in this repository because of data-use restrictions.

## Attribution and licence

The analyses and code were developed with AI assistance; all experimental measurements come from the cited studies. Original code is licensed under [MIT](LICENSE). External materials remain subject to the terms in [DATA_LICENSES.md](DATA_LICENSES.md).
