# Archived: soil_covariance analyses not carried into plant_to_soil

`plant_to_soil` (`scripts/er18_plant_to_soil.R`) replaces the earlier `soil_covariance` analysis
(`scripts/er18_pft_soil_variance.R`, outputs in `results/plant_grouping/soil_covariance/`). Both were deleted
on 2026-12-22. This note records what `soil_covariance` did that `plant_to_soil` does not, with its results, for
future reference.

**Recovery.** The script and figures 01-05 are in git at commit `3cb00d1` ("PFT figures with tree species; leaf-trait
and PFT covariation with soil"):
`git show 3cb00d1:scripts/er18_pft_soil_variance.R`. Later edits to the script (only colours changed to grey) and
figure 06 and all the `.tsv` tables were never committed and are gone; rerunning the `3cb00d1` script regenerates them.
The results below were read from those tables before deletion. The full write-up is section 3 of
`results/plant_grouping/CONCLUSIONS.md`.

## Already covered by plant_to_soil

- Two-set covariation (Mantel, co-inertia RV and drivers, regularized and sparse CCA): steps 4, figures 06-07,
  `04_covariation_summary.tsv`, `04_covariation_drivers.tsv` (13 groups, no space; also 7 traits on d15N sites).
- Leaf traits shared with the groups versus beyond them, every soil variable: step 3, figure 04 (13 groups instead
  of 7 PFTs; all sites instead of the 374 with coordinates).
- Groups-only / shared / leaf-only partition: step 2c, figure 05 (13 groups; best-explained variables only).

## Not in plant_to_soil

### 1. Other plant descriptions (`soil_variance_explained.tsv`, figures 01 and 03)

Predictor sets: PFT (7), fine PFT (11), fine PFT + tree sp. (13), leaf traits (6), PFT + leaf traits, fine PFT + tree
sp. + leaf traits, and species (68) as the ceiling for plant identity. Same 428 sites; adjusted R2, BH q, 10-fold CV R2
(20 repeats).

| Soil variable | PFT (7) | Fine PFT (11) | Fine PFT + tree sp. (13) | PFT + leaf | Fine PFT + tree sp. + leaf | Species (68) |
|---|---|---|---|---|---|---|
| All 13 (RDA, 383 sites) | 8 | 9 | 10 | 10 | 12 | 14 |
| Nitrate | 21 | 23 | 23 | 30 | 32 | 34 |
| Bulk density | 19 | 22 | 23 | 21 | 23 | 23 |
| Water content | 19 | 21 | 22 | 20 | 23 | 35 |
| Extractable org. C | 12 | 12 | 12 | 13 | 13 | 13 |
| Microbial N | 3 | 4 | 7 | 6 | 8 | 11 |

(adjusted R2, %.) Finer groups add 1-4 points over PFT; species overfits: at new sites (CV R2) it is below PFT + leaf
traits for every soil variable except water content. Conclusion then: PFT + leaf traits is the useful plant
description; nitrate is where the leaf traits add to the group (CV R2 27 %).

### 2. Space (figures 04 and 05, `leaf_soil_association.tsv`, `partition_leaf_pft_space.tsv`, `spatial_structure.tsv`)

374 sites with both sets complete and coordinates. Spatial predictors: PCNM eigenvectors of the coordinates (positive
eigenvalues), forward-selected on the soil matrix (13 kept).

| Test | Space not removed | Space removed |
|---|---|---|
| Mantel r (Pearson) | 0.21 | 0.21 (partial, given geographic distance) |
| RV | 0.12 | 0.11 (residuals on the PCNM vectors) |
| RDA adjusted R2 | 5.7 % | 4.3 % (partial RDA given space) |

All p = 0.001. Soil is weakly spatially structured (Mantel with geographic distance 0.05, p = 0.03); leaf traits are
not (0.00, p = 0.53). Partition of all 13 soil variables (adjusted R2): space only 11 %, PFT only 4.3 %, leaf + PFT
3.6 %, leaf + space 1.4 %, leaf only 0.6 %, PFT + space 0.4 %; 79 % unexplained. The leaf-soil association is not a
spatial artifact.

### 3. RDA details (`rda_leaf_soil.tsv`; 374 sites, 6 leaf traits)

- Forward selection (ordiR2step): leaf water content (cumulative adjusted R2 3.9 %), leaf N (4.4 %), d13C (4.9 %);
  all 6: 5.7 %.
- Marginal tests (each trait given the other five): each adds about 0.5 % (p 0.035-0.057) - collinear
  leaf-economics traits, no single one needed.
- RDA axes: axis 1 4.7 % (p = 0.001), axis 2 1.2 % (p = 0.014), axes 3-6 not significant.

### 4. Co-inertia and CCA with space removed (`covariation_summary.tsv`)

RV 0.11 (p = 0.001), co-inertia axis 1 96 % of the co-inertia; regularized CCA cross-validated r 0.58 (p = 0.001).
Same drivers as without space.
