# Measurements and analysis

The 2017 clinical-stage dataset comprises twelve assays across 137 antibodies; 131 antibodies overlap with the 2023 compilation. FLAb carries eleven of the 22 in-vitro endpoints reported in 2023. Modelling uses the table values on their original scales. For correlation and flag analyses, assay directions are oriented towards less favourable measurements; DNP has no reliable stated orientation.

## Readouts and transfer

| Readout | Training source | 2024 source | Interpretation |
|---|---|---|---|
| HIC | retention time (min), IgG | retention time (min), IgG | Hydrophobic interactions under the respective chromatographic protocols; longer retention is less favourable. |
| AC-SINS | plasmon wavelength shift (nm) | wavelength shift (nm) | Larger shifts indicate greater self-interaction; concentration and capture conditions matter. |
| CIC | retention time (min) | CIC column K | Chromatographic retention factor K differs from time; comparisons use ranks. |
| PSR | SMP score (0–1) | PSR normalised score | Non-specific binding to protein reagent; normalisation and display conditions matter. |
| DSF | Fab Tm (°C) | Fab Tm (°C) | Apparent thermal transition temperature; higher values generally indicate greater thermal stability. |
| Heparin | Hep.RT.3 | Heparin Column Rel RT | Retention on negatively charged heparin; higher retention suggests stronger non-specific interaction. |

The 2024 study selected 41 clones from 334 for physicochemical diversity and added two framework variants, yielding 43 CHO-produced IgGs. The framework and HCDR1/2 regions are predominantly germline, with diverse CDR3. Some assays use yeast display or Fab constructs. Source references and acquisition details are in [DATA_SOURCES.md](DATA_SOURCES.md).

## Descriptors and modelling

IMGT numbering assigns CDRs from fixed position intervals. Fv pI is the root of summed heavy- and light-variable-domain charges, with separate N/C termini. Charge product is the product of heavy and light domain charges; CDR net charge counts K/R minus D/E. Ridge fits ranks of the training outcomes, with standardisation and penalty selection within training data. The selected single descriptor is chosen by absolute training-set Spearman correlation, and held-out values are mapped to signed training percentiles. Random forest uses outcome ranks as its target.

CDR clusters use global-alignment identity of the six CDR strings joined with five separators, average linkage and a dendrogram distance cutoff of 0.4. The cutoff operates on clusters; individual cross-cluster pairs can retain high similarity. Closest-training CDR identity is calculated for every held-out antibody and summarised per assay and repeat. VH-family holdout uses IGHV1, IGHV3, IGHV4 or other.

## Metrics and limitations

Within-study metrics include Spearman correlation of pooled predictions per repeat and repeat-averaged out-of-fold ranks. Individual and cluster bootstrap intervals use fixed predictions; paired contrasts use the same resample for both models. The intervals capture conditional sampling variability, without refitting or model-selection uncertainty. The 23 assay comparisons are exploratory and correlated. Participation ratio describes effective statistical dimensionality, distinct from the number of biological mechanisms.

Cross-study models are fitted on the training panel and evaluated by rank correlation in the selected 2024 panel. Neither heavy nor light chains are identical to those in the training panels. Assay definitions, units, protocols and constructs vary between studies; transfer estimates apply to the measured readouts in this selected cohort.
