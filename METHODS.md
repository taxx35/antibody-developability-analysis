# Measurements and analysis

The 2017 clinical-stage dataset supplies twelve assays. The 2023 publication is a review and compilation of additional measured data on overlapping antibodies, not an entirely independent wet-lab panel. FLAb carries eleven of its 22 in-vitro assay endpoints. Assay values remain on the original table scales for modelling; larger-as-less-favorable orientation is used only for the correlation and flag analyses (DNP has no reliable stated orientation). The full 2017 panel has 137 antibodies; 131 overlap with the 2023 panel.

## Readouts and transfer

| Readout | Training source table | 2024 source table | Interpretation |
|---|---|---|---|
| HIC | retention time (min), IgG | retention time (min), IgG | Retention reflects hydrophobic interactions under the respective chromatographic protocols; longer is less favorable. |
| AC-SINS | plasmon wavelength shift (nm) | wavelength shift (nm) | Same nominal self-interaction proxy; larger shifts indicate more self-interaction. Concentration and capture conditions matter. |
| CIC | retention time (min) | CIC column K | Different reported scale; K is a chromatographic retention factor, not a time in minutes. No value-level pooling. |
| PSR | SMP score (0–1) | PSR normalized score | Nonspecific binding to protein reagent; assay normalization and display/sample conditions matter. |
| DSF | Fab Tm (°C) | Fab Tm (°C) | Higher apparent transition temperature is generally favorable; not a direct aggregation/stability guarantee. |
| Heparin | Hep.RT.3 in 2023 compilation | Heparin Column Rel RT | Retention on negatively charged heparin; high retention suggests stronger nonspecific interaction. Units/normalization differ or are not fully established for the compiled source; use ranks only. |

The 2024 paper reports antibody selection for broad physicochemical diversity, not a random validation cohort; 43 CHO IgGs were selected from 334 clones (41 initially selected, two additional framework variants). The source describes predominantly germline framework and HCDR1/2 with diverse CDR3. Some measurements also involve yeast display or Fab constructs (PSR and DSF). Input sequences are Fv sequences, not proof that every assay was conducted on isolated Fv.

Sources: [Jain 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5293111/), [Jain et al. 2023](https://doi.org/10.1080/19420862.2023.2200540), [Jain et al. 2024, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11296533/). The underlying method/units of every individual 2023 compiled row could not be verified against the publisher workbook; no protocol equivalence is asserted.

## Models and statistics

IMGT numbering assigns CDRs from fixed position intervals. Fv pI is the root of summed heavy/light variable-domain charges with separate N/C termini (isolated-domain approximation). The charge product is not a symmetry statistic. CDR net charge is a simple K/R minus D/E count. Ridge fits ranks of training outcomes, using standardization within each fit and inner validation; group-aware folds are used for the grouped schemes. Single-descriptor direction and selection are training-only, and each held-out value is mapped to a signed training-percentile scale. The forest uses ranks as the target.

The CDR clustering procedure uses global alignment of the six CDR strings joined with five separators, average linkage and a 0.4 dendrogram distance cutoff. This cut does not guarantee that held-out antibodies have no close training neighbors. For every held-out row, the closest training CDR similarity is calculated directly and summarized per assay/repeat. VH-family holdout uses IGHV1, 3, 4 or other. 

Within-study metrics use Spearman rho for pooled predictions per repeat, alongside repeat-averaged OOF ranks. Individual and cluster bootstrap percentiles are computed from fixed predictions. For contrasts, both prediction vectors share each resample. Neither interval refits models or measures full split/model selection uncertainty. Assays are correlated and 23 comparisons are exploratory.

For transfer, every feature/model fit uses only the training panel; rank metrics compare predictions with the corresponding test assay within the selected 2024 panel. There is no shared chain identity. This is conditional generalization to the provided panel, not prospective clinical validation.

The four figures summarize the executed aggregate analyses. The models estimate experimental readouts, not clinical approval or manufacturing suitability.
