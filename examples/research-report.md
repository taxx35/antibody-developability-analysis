# Research report — experimental antibody developability

**Scope:** retrospective research summary of previously published aggregate analysis; no underlying proprietary or non-commercial assay measurements are redistributed. This is not a commercial data product.

## Main findings

| Question | Finding | Qualification |
|---|---|---|
| Assay relationships | Participation ratio 4.76 (95% bootstrap interval 4.06–5.22) across 12 assays and 137 antibodies. | Assays are correlated; no single readout covers all properties. |
| Model comparison | Median ridge improvement over the best training-selected single descriptor: +0.055 Spearman under CDR-grouped validation. | Many paired intervals include zero. |
| Sequence-aware validation | Fraction with nearest training CDR identity ≥ 0.60: 0.593 random, 0.398 grouped. | Median random-minus-grouped ridge rank correlation +0.004 across 23 assays. |
| External transfer | Fv pI versus heparin retention in 43 selected IgGs: Spearman 0.742 (95% CI 0.507–0.892). | Assay protocols and construct formats differ; most other endpoints transferred less clearly. |

## Recommended interpretation

Use the simple descriptor as a comparison baseline. Validate performance separately for each assay and study; report interval estimates and sequence similarity controls. Do not infer clinical success, causal effects or experimental validity of prospective mutations.

## Reproducibility and rights

See [methods](../METHODS.md), [data sources](../DATA_SOURCES.md), [reproduction](../REPRODUCTION.md) and [data licensing](../DATA_LICENSES.md). Source measurements and individual sequences are not included. This report is a research summary; separate reuse-permitted data and a defined commercial scope are required for client work.
