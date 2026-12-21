# Leaf traits and the machine-learning vegetation classification (ER 2018 NEON sites)

Subanalysis of `plant_functional_groups`. Question: how do the measured leaf traits covary with the machine-learning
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
