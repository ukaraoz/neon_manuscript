# ER 2018 soil variance, PCA and dimensionality reduction: conclusions

Workflow: `scripts/er18_soil_variance_pca.R`; outputs in this folder. Figures are numbered in the order the
script makes them (01 data availability, 02 QC boxplots, 03 onward the analysis). This file is updated as each
question is answered; numbers are from the latest run.

## 1. Do the measured ranges make sense? (QC)

Figure: `02_qc_boxplots`; tables: `qc_issues.tsv`, `qc_flagged_values.tsv`, `qc_flags.tsv`.

- Most variables are within plausible ranges for montane soils. 5 values were set to missing and 249 flagged
  but kept.
- **Removed (set to NA):** volumetric water content below 0 (342, 345), above 1 (203) or above the soil's total
  porosity (368); total N at 436 (0.016 %, TOC/N 177; next lowest 0.11 %).
- **Total extractable N is bimodal:** 67 sites at 50 to 190 ug/g with almost none between 30 and 50. The other
  soil variables do not predict it (the high group sits 6.3 model SDs above the normal-group prediction), and it is
  associated with collection date (p = 0.0004), sampling area (p = 0.0003) and runs of site numbers (p = 0.001).
  Most likely a lab batch. Kept and flagged; dissolved organic N (derived from it) carries the same group.
- **TIC is probably not carbonate:** it does not follow pH, and 94 sites have more than 0.5 % at pH below 6.
  Kept under its own name with this caveat.
- **TOC and loss on ignition disagree:** TOC exceeds loss on ignition at 45 sites (impossible, organic matter is
  about 50 % C) and is below 0.2 x LOI at 2. LOI is a separate 2022 subsample; TOC is used and LOI left out.
- **Microbial biomass:** C:N below 2 at 14 sites (impossible for cells); biomass C there is probably a failed
  measurement. Flagged only.
- **Ammonium:** one spike at 322 (51 ug/g, about 25x the median), kept and flagged; 5 ammonium and 16 nitrate
  zeros are below detection.
- **DNA yield** (lab extraction yield, 10 sites below 0.7 ng/ul) is left out of the analysis.
- Bulk density below 0.2 g/cm3 (4 sites) is plausible: these are organic soils.

## 2. Which variables go into the analysis, and which are derived?

- 13 variables: bulk density, water content, microbial biomass C and N, extractable organic C, total extractable
  N, nitrate, ammonium, dissolved organic N, pH, TOC, TIC, total N. All but bulk density and pH are log10
  transformed (nitrate and ammonium with a small offset), then z-scored.
- Exactly derived in the raw data and therefore not analysed alongside their parts: dissolved inorganic N
  (nitrate + ammonium), microbial C:N (C / N), TC (TOC + TIC), TOC (TOC400 + ROC; TOC is used instead of its
  parts). Dissolved organic N (total extractable N - inorganic N) is still in the PCA; its dependency shows as a
  near-zero last eigenvalue (PC13, 0.016). Whether to keep it is an open question.
- Complete cases after QC: 393 of 438 sites (398 before QC).

## 3. Is missing data concentrated on sites or vegetation types, or random?

Figure: `01_data_availability`; table: `data_availability.tsv`.

- 207 of 8,720 site x variable cells (2.4 %) are missing or removed by QC, across 20 soil variables and 436 sites
  with at least one value.
- **Concentrated on a few sites:** 381 sites (87 %) have every variable. The gaps are in 55 sites, and 17 sites
  missing 6 or more variables hold 70 % of all gaps (for example 020, 038, 041, 088 and 373 each miss 11 or 12).
- **Missing in whole measurement blocks, not single values:** the commonest patterns are a whole lab package
  missing together: the C/N combustion block (TOC400, ROC, TIC, TOC, TC, N; 8 sites, 3 also without pH), the
  microbial plus extractable block (microbial C and N, extractable C and N, nitrate, ammonium; 8 sites), and the
  physical block (bulk density, water content, loss on ignition; 7 sites). Single-variable gaps are mostly pH (9)
  and loss on ignition (9).
- **Not tied to sampling area or vegetation type:** the share of sites with any gap varies from 1 of 40 (SG) to
  10 of 40 (US), but not significantly (Fisher p = 0.12); by vegetation type Meadow 15 %, Shrubs 8 %, Trees 14 %
  (p = 0.13). The number of gaps per site does not differ by area (Kruskal p = 0.09) or vegetation (p = 0.18).
- **Not clustered along site number** (runs test p = 0.36), although a few neighbours are missing together (PH
  trees 038, 039 and 041; Rock 292 and 293).
- Conclusion: missingness looks like lost samples or lab packages at individual sites, unrelated to the design
  factors, so complete-case analysis is unlikely to bias the area and vegetation comparisons. The imputation check
  (section 6) agrees.

## 4. How much soil variation do sampling area and vegetation type explain?

Figure: `04_variance_partition`; tables: `variance_partition_*.tsv`, `permanova.tsv`.

- Multivariate (393 sites, 13 variables): sampling area alone 17.0 %, vegetation type alone 4.9 %, shared about
  0, unexplained 78.1 % (adjusted R2). PERMANOVA (marginal): area R2 0.193, vegetation 0.052, both p = 0.001.
- Most soil variation is within area and vegetation type.
- By variable, area dominates pH (41 %), TIC (33 %), microbial N (27 %) and total N (19 %); vegetation type
  matters most for nitrate (14 %), bulk density (13 %), extractable organic C (11 %), TOC (9 %) and water
  content (9 %). Microbial C, ammonium and extractable N are almost unexplained by either (85 to 89 %).

## 5. What are the main axes of soil variation (PCA)?

Figures: `05_pca_scree`, `06_pca_biplot`, `07_pca_by_sampling_area`; tables: `pca_variance.tsv`, `pca_loadings.tsv`.

- Parallel analysis keeps 4 components: 28.2, 14.0, 13.2 and 11.2 % (66.6 % together).
- PC1 is an organic matter axis: TOC, total and extractable N, dissolved organic N and microbial N together,
  against bulk density.
- PC2 contrasts moist, microbially rich soils (water content, microbial C and N) with ammonium, nitrate, pH and
  extractable C. PC3 is total N and TIC against the extractable-N variables. PC2 and PC3 have nearly equal
  eigenvalues, so they are best read as a plane rather than as two separate axes.

## 6. Do the conclusions hold under robustness checks?

Figures: `08_pca_ext_N_high_group`, `09_pca_robust_vs_classical`, `10_tsne`, `11_ext_N_high_group_prediction`;
tables: `organic_soils_check.tsv`, `ext_N_high_group_tests.tsv`, `sensitivity_imputation.tsv`.

- **Organic soils** (5 complete-case sites with TOC above 20 %): dropping them leaves PC1 unchanged (congruence
  0.998).
- **Robust PCA (MCD):** PC1 agrees with the classical PCA (0.983). PC2 and PC3 rotate within the same plane
  (canonical cosines 0.934 and 0.846), as expected from their near-equal eigenvalues. The robust fit marks all 67
  high extractable-N sites as outlying, and 28 % of the others.
- **High extractable-N group:** after area and vegetation it explains 13 % of the multivariate variation with all
  13 variables, but only 1.9 % without the two extractable-N variables, so it is essentially a two-variable
  artefact rather than a different kind of soil. Open question: add a PCA run without total extractable N and
  dissolved organic N.
- **Missing data:** imputing the 34 values of sites missing at most 2 variables (418 sites) changes nothing of
  substance: PC1 congruence 0.998, variance partition and PERMANOVA within 0.5 percentage points.

## Open questions

- Keep dissolved organic N in the PCA, or drop it as derived?
- Add a comparison PCA without total extractable N and dissolved organic N?
