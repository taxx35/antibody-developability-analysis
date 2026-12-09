# Reproduction and numerical checks

The analyses were executed using Python 3.12.16 and the versions in [requirements.txt](requirements.txt). Numbering used ANARCI 2026.2.13.2 and HMMER 3.4. The pinned FLAb revision contains 37 verified input files; the checksum manifest is included.

| Analysis | Executed outputs |
|---|---|
| IMGT numbering | 359 unique chains, all numbered (181 heavy, 165 kappa, 13 lambda) |
| Assay relationships | 12 assays in 137 antibodies; 2017/2023 overlap and flag sensitivity |
| Within-panel validation | 23 assays, 299 model/scheme rows, 115 paired contrasts and 483 nearest-training similarity summaries |
| Cross-study transfer | 24 model/assay combinations, 43 held-out IgGs, no identical training heavy or light chains |
| Figures | Four figures in PNG and PDF |

The principal methodological checks cover separate heavy/light termini for Fv pI, training-only percentile calibration of single descriptors, group-aware inner tuning, closest-training CDR identity and CDR-cluster resampling. Earlier analyses using simpler calibration gave median ridge-minus-single contrasts of +0.063/+0.056/+0.080 for random/CDR/VH-family validation. In the final analysis these are +0.054/+0.055/+0.055. The random-minus-grouped median remains near zero (+0.004). These comparisons motivate the final implementation; uncertainty intervals condition on fixed predictions.

The component commands in [scripts/reproduce.sh](scripts/reproduce.sh) were executed using their pinned environments; the assembled wrapper calls the same components. Fifteen tests passed without source data, covering descriptor definitions, training-only transformations, inner-group separation, ridge equivalence and sequence similarity. Full reproduction requires source acquisition. Measurements were not independently reconciled to the unavailable 2017 publisher workbooks; see [DATA_SOURCES.md](DATA_SOURCES.md).
