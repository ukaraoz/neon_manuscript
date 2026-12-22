# Leaf traits and the machine-learning vegetation classification (ER 2018 NEON sites)

Subanalysis of `plant_grouping`. Question: how do the measured leaf traits covary with the machine-learning
vegetation classification of these sites (Falco et al., ESS-DIVE doi:10.15485/1602034)?

## 1. Do the repo's leaf traits match the published ESS-DIVE leaf data?

**Method.** Script `scripts/er18_leaf_data_essdive_check.R`, tables in `leaf_data_check/`. The repo's leaf table
(`data/ER18/raw/NEON_LeafTraits_master_11.28.2023.csv`, the source of `data/ER18/ER_2018_NEON_leaf-traits.csv`,
438 sites) is compared, site by site, with:

- doi:10.15485/1631278, site-level foliar C, N and d13C (`CN_Results_Foliar.csv`, 473 sites);
- doi:10.15485/1618132, leaf mass per area and leaf water content: one sample per tree or shrub site
  (`lma_site_samples.csv`, 269 sites) and one sample per meadow species and sampling area
  (`lma_meadow_area_samples.csv`, 192 samples);
- doi:10.15485/1618130, plot species cover (`fractional_cover.csv`), to test how the repo's meadow values were derived.

The ESS-DIVE files are in `data/ER18/raw/essdive/<package>/`.

**Results.**
- **C, N, d13C are the published values.** 433 of the 434 sites with values in both are identical.
  - The exception is 240-ER18 (shrub): repo N 5.10 %, C 46.98 %, d13C -25.67; ESS-DIVE N 5.255 %, C 47.7 %,
    d13C -25.715. This looks like a different analytical run (or a single run against the mean of two).
- **The repo's C:N column is the molar ratio.** It equals (C/N) x 14.007/12.011 at every site, so it is 1.166 times
  the mass ratio that the two weight percentages give. The analyses so far are unaffected: they scale every trait,
  and a constant factor changes nothing. But a table or figure that reports leaf C:N values must say "molar".
- **Tree and shrub LMA and leaf water content are the published values.** All 232 sites with both are identical,
  within the 0.05 rounding of the published file.
- **Four tree sites have no leaf traits in the repo, but ESS-DIVE has part of them:**
  - 181-ER18 and 328-ER18 (spruce) have LMA and leaf water content in ESS-DIVE but no C, N or d13C;
  - 331-ER18 (fir) and 400-ER18 (spruce) have C, N, d13C and leaf water content in ESS-DIVE, but no LMA (no leaf
    area was measured).
  - Not one of the four would gain all 6 traits, so the 6-trait analyses keep the same sites.
- **Meadow LMA and leaf water content are derived values, and the recipe is not documented.** ESS-DIVE has no site
  values for the 202 meadow sites, only species values per sampling area. The repo's site values behave like
  cover-weighted means of those species values (r = 0.95 for LMA, 0.98 for leaf water content). But a plain
  cover-weighted mean reproduces only 28 sites exactly for LMA (7 for leaf water content), and some differ by up to
  48 g/m2 (200-ER18, 201-ER18). Even at sites where every species has a measured value, only 28 of 170 match. So the
  repo used a different weighting or gap-filling rule.
- **d15N is not in either package.** The repo has d15N for 337 sites from another source, which is already excluded
  from the leaf traits.
- **ESS-DIVE has 35 sites that are not in the repo (439-ER18 to 478-ER18).** They were sampled on 19-30 July 2018 in
  Lower and Upper Slate River, Lower Coal Creek, Redwell Basin, Pumphouse and Coal Creek Iron Gossen. They are
  mostly riparian willows (Salix geyeriana, wolfii, planifolia, boothii, drummondiana), plus a few sedges and
  conifers. They have no soil data in this repo, so they fall outside this set.

**Conclusion:** for trees and shrubs, and for leaf C, N and d13C everywhere, the repo's leaf data are the published
data. The open issues are:
1. the meadow LMA and leaf water content, which are site-level values derived by an undocumented rule;
2. one site, 240-ER18, with different C, N and d13C values;
3. the C:N column, which is molar.

## 2. The map's predicted class at each site

**Method.** Script `scripts/er18_ml_classification_sites.R`. The classified map (`Classification_map.tif`, 1 m,
UTM 13N; 27 classes in the legend, 25 present in the map) was downloaded from the same package into
`data/ER18/raw/essdive/1602034_veg_classification/Classification_map/` (130 MB, gitignored). Each site's latitude and
longitude are projected onto the map, and the class is read at the pixel under the site and as the most frequent
class in the 3 x 3 m window around it (tolerance for GPS offset). Outputs: `site_ml_classes.tsv` (per site),
`ml_vs_field_type.tsv`, `ml_vs_field_summary.tsv`, `predicted_class_counts.tsv`, figure `01_predicted_classes`.

**Results.**
- **427 of the 438 sites get a class**; the other 11 have no coordinates. All 427 are also rows of the classifier's
  reference (training) table, `reference_data_veg.csv`, whose label is the plant identified in the field. So the
  map's class at these sites is an in-sample prediction, and its agreement with the field is not an independent accuracy.
- **10 sites fall on unclassified pixels** (code 0, gaps in the map); 8 of them get a class from the 3 x 3 window, and it
  matches the field species.
- **Agreement with the field vegetation type:** 90.9 % at the pixel, 95.1 % with the 3 x 3 majority.

  | Field vegetation type | Map: Tree | Map: Shrub | Map: Meadow | Map: barren | Unclassified |
  |---|---|---|---|---|---|
  | Meadow (191) | 0 | 8 | 183 | 0 | 0 |
  | Shrubs (119) | 0 | 100 | 15 | 4 | 1 |
  | Trees (107) | 105 | 2 | 0 | 0 | 9 |

  Shrubs are the weak class: 15 map as meadow and 4 as barren.
- **Genus:** where the field genus is one of the map's genus classes (334 sites), the pixel agrees at 79 %.
- **Class distribution** (423 sites with all six leaf traits, figure 01): 23 classes, dominated by general meadow (107),
  Salix (73), Picea (54), Ligusticum (31), Veratrum (23) and Populus (22); ten classes have 7 sites or fewer. Delphinium and
  Osmorhiza are in the map legend but never assigned, so sites of those genera get other classes.

## 3. How much of the leaf traits do the map classes explain?

**Method.** In `scripts/er18_plant_functional_groups.R` (part 2), "ML class" is added as one more resolution: the map
class at the pixel under the site (22 classes, unclassified pixels left out), on the 407 of the 432 compared sites that
have one. Same statistics as the other resolutions: adjusted R2, F test (redundancy analysis for the 6 and 5 traits
together, 999 permutations) and 10-fold cross-validated R2 (20 repeats). It is the first column of
`../leaf_traits/01_leaf_traits_by_resolution`; values in `../leaf_traits/variance_explained_by_resolution.tsv`. It is
computed after the other resolutions, so their values are unchanged.

**Results** (adjusted R2; cross-validated in brackets for single traits):

| | ML class (22) | Veg. type (3) | PFT (7) | Genus (56) | Species (68) |
|---|---|---|---|---|---|
| 6 leaf traits | 66 % | 46 % | 61 % | 71 % | 72 % |
| 5 leaf traits (w/o d13C) | 75 % | 54 % | 72 % | 80 % | 81 % |
| Leaf mass per area | 95 % (95) | 65 % | 94 % (94) | 97 % | 97 % |
| Leaf C:N | 91 % (90) | 64 % | 89 % (89) | 93 % | 93 % |
| Leaf water content | 80 % (79) | 67 % | 79 % (79) | 90 % | 90 % |
| Leaf N | 77 % (75) | 52 % | 71 % (70) | 85 % | 86 % |
| Leaf C | 32 % (28) | 22 % | 25 % (24) | 37 % | 40 % |
| Leaf d13C | 22 % (18) | 5 % | 8 % (7) | 25 % | 28 % |
| Leaf d15N | 4 % (-3) | 0 % | 2 % | 12 % | 14 % |

- **The map classes explain as much as the PFTs or a little more** for every trait, and hold up at new sites
  (cross-validated values within 1 to 5 points of the in-sample ones; leaf d15N is not predicted at new sites).
- **The gain over PFT is in leaf d13C and leaf C** (d13C 22 % against 8 %). The map classes are mostly genera, and they
  keep species apart that the PFTs merge (the four tree species, and the main meadow forbs), which is where d13C and leaf C
  vary. For leaf mass per area, C:N and water content they add only 1 to 2 points over PFT.
- **They stay below genus and species** (6 traits 66 % against 71-72 %), mostly because 107 meadow sites get only the
  general meadow class.
- **Caveats:**
  - every site was a training point of the classifier, so this measures how well the map reproduces the plant
    identified in the field, not how well it would predict leaf traits at sites it has not seen;
  - the ML column uses 407 sites and the others 432, so the comparison is close but not on identical sites.

**Conclusion:** at these sites the ML classes carry about the same leaf-trait information as the PFTs, plus some
species-level information for d13C and leaf C. Whether the map is useful away from the sampled sites can't be judged
from these data, because the sites trained it.

