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
  (section 8) agrees.

## 4. How many samples, and how many have the full set of variables?

Figure: `01_data_availability`; table: `data_availability.tsv`.

- The soil table has 438 samples (sites); 436 have at least one soil value (304 and 305 have none).

| Variable set | Full set, before QC | Full set, after QC |
|---|---|---|
| All 20 soil variables | 385 (88.3 % of 436) | 381 (87.4 %) |
| 13 PCA variables | 398 (91.3 % of 436) | 393 (90.1 %) |

- QC removes the full set from 4 sites for the 20 variables (342, 345, 368 water content; 436 total N) and from 5
  for the 13 PCA variables (also 203, whose water content was removed while the site already lacked loss on
  ignition and DNA yield, which are not PCA variables).
- Percentages of all 438 samples: 87.9 % and 87.0 % (20 variables), 90.9 % and 89.7 % (13 variables).

## 5. How do the soil variables correlate, and does that match known soil relationships?

Figure: `03_correlations`; table: `correlations_spearman.tsv` (Spearman rho, 13 analysis variables, pairwise
complete). Expected relationships are from general soil science; "matches" means the sign and rough strength agree.

**Relationships that match expectations**

- **Bulk density falls as organic C rises (rho = -0.61).** Organic matter has a low particle density and builds
  porous aggregates, which is why pedotransfer functions predict bulk density from organic C. Bulk density is also
  negatively related to microbial C and N, extractable C and N (all about -0.38) and water content (-0.29): dense,
  mineral soils hold less organic matter, less biomass and less water.
- **Microbial biomass C and N go together (rho = 0.60).** They come from the same fumigation extraction, and
  microbial C:N is fairly constrained (typically 5 to 10). The correlation is lower than usual because of the 14
  sites with impossible C:N below 2 (section 1).
- **Microbial biomass rises with water content (0.45 to 0.49) and organic C (0.27 to 0.32).** Moisture and substrate
  are the main controls on biomass. The link with organic C is weaker than in most surveys (often 0.6 to 0.8),
  again partly because of the failed biomass measurements.
- **Extractable organic C scales with total organic C (rho = 0.51).** The dissolved pool is a small, roughly
  constant share of soil organic C (always below 2 % here). It also goes with ammonium (0.29): both are released
  as organic matter decomposes.
- **Nitrate and ammonium are positively related (rho = 0.32), and nitrate rises with pH (0.26).** Ammonium is the
  substrate for nitrification, and nitrifiers are inhibited in acidic soils, so nitrate accumulates where ammonium
  supply and pH allow it.
- **Nitrate is negatively related to dissolved organic N (-0.20).** This matches the model of a shift from an
  organic-N-dominated cycle (N-poor sites, microbes take up organic N directly) to one where mineralization
  outruns demand and nitrate accumulates.
- **pH is nearly independent of everything else (|rho| below 0.27).** pH is set mostly by parent material and
  location (41 % explained by sampling area, section 6), not by organic matter or nutrients at these sites.

**Relationships that are built in, not soil processes**

- **Total extractable N and dissolved organic N (rho = 0.86).** Dissolved organic N is computed as total
  extractable N minus nitrate and ammonium, and the inorganic part is small, so the two are nearly the same
  variable. Both also carry the high extractable-N batch (section 1).
- **Water content with total extractable N and dissolved organic N (0.45).** Plausible biologically (wet soils
  accumulate dissolved organic N), but water content also enters the per-gram calculation of extractions done on
  field-moist soil, so part of this may be arithmetic.

**Relationships that contradict expectations: total N looks unreliable**

- **Total N barely tracks organic C (rho = 0.39; 0.32 with loss on ignition).** In soils, organic C and total N
  normally correlate above 0.9, because almost all soil N is organic and C:N varies within a narrow range (about
  10 to 25 in mineral soils). TOC, by contrast, tracks loss on ignition well (0.77), a separate method on a separate
  subsample, so TOC behaves as expected and total N does not.
- **The implied C:N ratios are often implausible:** TOC/N is below 8 at 21 sites, above 30 at 67 and above 50 at
  27. The 12 organic soils (TOC 20 to 55 %) mostly have total N of only 0.25 to 0.3 %, the same as ordinary
  mineral soils, giving C:N of 70 to 200. Organic horizons are typically 1 to 2 % N with C:N of 20 to 40.
- **Total N instead tracks TIC (rho = 0.70) and ROC (0.51),** the fractions released at high temperature, with
  TIC about 1.3 x total N at most sites (interquartile range 1.1 to 1.8). The link holds within low, medium and
  high TOC sites (0.55 to 0.72), so it is not driven by organic matter. TIC also does not behave like carbonate
  (section 1).
- **Interpretation:** total N, TIC and probably ROC appear to share a measurement artefact (instrument run,
  calibration or the combustion step that releases them) rather than reflect soil N and carbonate. This matters for
  the analysis: PC3 is essentially a "TIC + total N" axis (section 7) and may be measurement structure, not soil
  variation. Microbial N also tracks organic C (0.32) better than total N (0.18), consistent with total N being the
  odd one out.
- **Recommendation:** ask the data providers how total N was measured (instrument, combustion temperature,
  standards) before using it or C:N ratios; meanwhile consider running the PCA without total N and TIC as a check.
- **Are these inconsistencies caused by the QC-flagged values? No.** They come from the correlation matrix and the
  TOC/N ratios, not from the range QC. Total N has only one QC issue (one value < 0.05 %, removed). Recomputing the
  correlations without the flagged sites (Spearman):

  | Pair | All sites | Without TIC > 0.5 % at pH < 6 (94 sites) | Without TOC / LOI flags (47) | Without ROC = 0 (10) | Without any of these (140) |
  |---|---|---|---|---|---|
  | N ~ TOC | 0.39 | 0.33 | 0.44 | 0.39 | 0.37 |
  | N ~ loss on ignition | 0.32 | 0.27 | 0.37 | 0.32 | 0.32 |
  | N ~ TIC | 0.70 | 0.61 | 0.69 | 0.72 | 0.62 |
  | N ~ ROC | 0.51 | 0.37 | 0.50 | 0.54 | 0.40 |
  | TOC ~ loss on ignition | 0.77 | 0.77 | 0.86 | 0.77 | 0.85 |

  In the 286 unflagged sites, TOC/N still exceeds 50 at 10 sites and 30 at 39, and TIC is still about 1.2 x total N
  (IQR 1.05 to 1.5). Dropping the flagged sites weakens the N–TIC and N–ROC links somewhat (the flagged TIC sites
  are part of the pattern) but leaves total N as weakly tied to organic C as before. Dropping the TOC / LOI flags
  improves TOC ~ LOI (0.86) but not N ~ TOC, so the problem sits in total N, not in the flagged TOC values.

## 6. How much soil variation do sampling area and vegetation type explain?

Figure: `04_variance_partition`; tables: `variance_partition_*.tsv`, `permanova.tsv`.

- Multivariate (393 sites, 13 variables): sampling area alone 17.0 %, vegetation type alone 4.9 %, shared about
  0, unexplained 78.1 % (adjusted R2). PERMANOVA (marginal): area R2 0.193, vegetation 0.052, both p = 0.001.
- Most soil variation is within area and vegetation type.
- By variable, area dominates pH (41 %), TIC (33 %), microbial N (27 %) and total N (19 %); vegetation type
  matters most for nitrate (14 %), bulk density (13 %), extractable organic C (11 %), TOC (9 %) and water
  content (9 %). Microbial C, ammonium and extractable N are almost unexplained by either (85 to 89 %).

## 7. What are the main axes of soil variation (PCA)?

Figures: `05_pca_scree`, `06_pca_biplot`, `07_pca_by_sampling_area`; tables: `pca_variance.tsv`, `pca_loadings.tsv`.

- Parallel analysis keeps 4 components: 28.2, 14.0, 13.2 and 11.2 % (66.6 % together).
- PC1 is an organic matter axis: TOC, total and extractable N, dissolved organic N and microbial N together,
  against bulk density.
- PC2 contrasts moist, microbially rich soils (water content, microbial C and N) with ammonium, nitrate, pH and
  extractable C. PC3 is total N and TIC against the extractable-N variables. PC2 and PC3 have nearly equal
  eigenvalues, so they are best read as a plane rather than as two separate axes.

## 8. Do the conclusions hold under robustness checks?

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

- Total N: how was it measured, and should it (with TIC) stay in the analysis? (section 5)

- Keep dissolved organic N in the PCA, or drop it as derived?
- Add a comparison PCA without total extractable N and dissolved organic N?
