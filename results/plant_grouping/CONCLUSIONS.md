# Plant functional groups (PFTs) of the ER 2018 NEON sampled plants

Running conclusions for `scripts/er18_plant_functional_groups.R`; outputs in this folder. Sections are added in the
order questions are asked. This analysis uses plant information only: no soil or microbial variables.

## 1. Grouping plants into functional types

**Rule.** Groups are built only from documented traits (`ER_2018_NEON_plant-traits.tsv`, FungalRoot and USDA PLANTS):
- **Level 1, growth form:** tree, shrub, forb, graminoid.
- **Fine PFT (11 groups):** growth form crossed with:
  - leaf habit (woody plants only);
  - mycorrhizal type;
  - N fixation (forbs only).
- **PFT (7 groups):** fine groups with at least 15 sites are kept. A smaller group is merged, within its growth form,
  into the group of the same mycorrhizal type, otherwise into the largest group. If all groups of a growth form are
  small, they become one group. Each merge is listed in `pft_rules.tsv`.

| PFT | Sites | Contents |
|---|---|---|
| Evergreen conifers | 88 | Engelmann spruce, subalpine fir, lodgepole pine (EcM) |
| Deciduous EcM trees | 29 | Aspen |
| EcM shrubs | 78 | Willows (71), plus ericoid dwarf blueberry (7) merged in as the largest shrub group |
| AM shrubs | 47 | Shrubby cinquefoil, elderberry, snowberry, gooseberry, twinberry; sagebrush and juniper (evergreen AM, 9) merged in |
| N-fixing forbs | 17 | Peavine, lupines |
| AM forbs | 156 | All other forbs; non- or facultatively mycorrhizal forbs (12) merged in |
| Graminoids | 17 | Grasses (AM, 12) and sedges/rush (NM, 5) |

- **Coverage:** 432 of 438 sites get a group. The other six sampled bare soil, litter or an unidentified forb.
- **Changes from the earlier proposal** (which was written from general knowledge):
  - shrubby cinquefoil is AM in FungalRoot (species-level records), so it joins the AM shrubs instead of forming an
    ectomycorrhizal group with the willows;
  - the documented rule cannot separate willows from other EcM shrubs, so dwarf blueberry joins them.
- **Weak points of the rule:**
  - the ericoid merge;
  - three AM shrubs (cinquefoil, snowberry, twinberry) lack a USDA leaf-habit value and are treated as deciduous,
    which is correct for all three;
  - lupines are "AM/NM" in FungalRoot at genus level.

## 2. Do the groups separate the measured leaf traits?

**Method.** Six leaf traits are used: leaf C, leaf N, leaf C:N, d13C, leaf mass per area and leaf water content.
Leaf d15N is excluded: it records the site's N cycle (N source, nitrification, mycorrhizal fractionation) more than a
property of the plant, and it is missing at 101 sites. It is still tested on its own (331 sites) and shown as a separate row
at the bottom of figure 01: no plant grouping explains it at new sites (cross-validated R2 at most 4 %, family). For each leaf trait, the variance explained (adjusted R2) and its cross-validated value at new sites, for
each resolution:

- vegetation type (3 groups), growth form (4);
- PFT (7), fine PFT (11), fine PFT with the tree groups split into their 4 species (13);
- family (25), genus (56), species (68).

All resolutions are compared on the same 432 sites. Figure 01 also has, as its first column, the class of the
machine-learning vegetation map at each site ("ML class", 22 classes, 407 of the 432 sites; see
`ml_classification/CONCLUSIONS.md`, section 3).

**Figures:** `leaf_traits/01_leaf_traits_by_resolution`, `leaf_traits/02_leaf_trait_pca_by_pft`,
`leaf_traits/03_crossvalidated_by_resolution`; table `leaf_traits/variance_explained_by_resolution.tsv`.

**Results.**
- **The 7 PFTs capture most of what species identity explains.** For the 6 leaf traits together: PFT 61 %, species
  72 %, against 46 to 47 % for vegetation type or growth form. Going from 4 growth forms to 7 PFTs gains 14 points;
  going from 7 PFTs to 68 species gains 11 more.
- **Without d13C (5 traits) the groups explain more, and the gap to species stays the same:** vegetation type 54 %,
  PFT 72 %, fine PFT 73 %, family 74 %, genus 80 %, species 81 %. d13C is the trait the groups explain least (8 % at
  PFT level), so dropping it raises every resolution by 8 to 11 points.
- **Results by trait** (cross-validated):

  | Leaf trait | PFT | Species | Growth form | Verdict |
  |---|---|---|---|---|
  | Leaf mass per area | 94 % | 95 % | 65 % | Effectively all at PFT level |
  | Leaf C:N | 89 % | 91 % | 63 % | Effectively all at PFT level |
  | Leaf water content | 79 % | 86 % | 71 % | Most at PFT level |
  | Leaf N | 70 % | 82 % | 54 % | Most at PFT level; species adds 12 points |
  | Leaf C | 24 % | 27 % | 23 % | Weakly structured at any resolution |
  | Leaf d13C | 7 % | 19 % | 5 % | Species-specific, not functional |

  - d13C reflects water-use efficiency and site water status, so it depends on species rather than function.
- **The fine PFTs (11) add little over the 7 PFTs** (1 to 4 points), so the merges cost almost nothing. The finer
  taxonomic levels fit leaf C and d13C in-sample but lose much of it at new sites.
- **Splitting the trees into their 4 species adds 1 to 5 points, and the gain holds at new sites.** Fine PFT + tree
  species (13 groups): 6 traits 65 % (fine PFT 63 %), 5 traits 75 % (73 %). The gain is largest for leaf C (31 % against
  26 %), leaf d13C (13 % against 10 %) and leaf C:N (92 % against 90 %), where Engelmann spruce, subalpine fir and
  lodgepole pine differ; leaf N gains nothing. Aspen is the only deciduous tree, so only the evergreen conifer group
  (88 sites) is actually split. With 13 groups this matches family (25 groups) on all traits but leaf N and d13C; the
  rest of the gap to species is within forbs and shrubs, not trees.
- **The PCA shows one dominant split.** Evergreen conifers separate completely on the first axis (61 % of
  variance), with high leaf mass per area and high C:N. The other six groups overlap along a gradient: forbs, N-fixers
  and graminoids at the high leaf N and water content end; aspen, EcM shrubs and AM shrubs in the middle. Aspen sits
  highest on leaf C and d13C. With the conifers split by species (figure 02 shows the PFTs with the 4 tree species
  separate), spruce sits furthest out on the first axis, while fir and pine overlap each other on its inner side.
- **The ML map classes explain about as much as the PFTs, or a little more** (ML class 66 % for the 6 traits, PFT 61 %,
  genus 71 %). They do clearly better than PFT on leaf C and d13C, where they split species the PFTs lump together.
  The map was trained on these same sites, so this is the map reproducing the field identity, not an independent
  prediction (details in `ml_classification/CONCLUSIONS.md`, section 3).
- **Conclusion:** the 7-group PFT is a good resolution for leaf economics. It is the coarsest grouping that explains
  nearly as much as species for leaf mass per area, C:N, water content and N. It doesn't capture d13C, which is
  species-specific.
- **Next step:** test whether the PFTs, compared with species, explain the soil data about as well (section 3).

## 3. How much of the measured soil properties do the PFTs and the leaf traits explain?

**Method.** Script `scripts/er18_pft_soil_variance.R`, outputs in `soil_covariance/`. The 13 soil variables after QC
(log-transformed except bulk density and pH) are explained by:

- the groups: PFT (7), fine PFT (11), fine PFT + tree species (13);
- the 6 leaf traits (standardized, additive linear model; d15N not used);
- groups and leaf traits together;
- species (68), as the ceiling for plant identity.

All sets use the same 428 sites (PFT and all 6 leaf traits present). For each soil variable: adjusted R2, F test with
BH q, and 10-fold cross-validated R2 (20 repeats). All 13 together: redundancy analysis (383 complete sites). A
variance partition splits what the group explains alone, what the leaf traits explain alone, and what they share.
Sampling area is not included, so the numbers are associations: plants and soils both follow site conditions.

**Figures:** `soil_covariance/01_soil_variance_explained`, `02_partition_pft_vs_leaf`, `03_crossvalidated`.

**Results.**
- **Plants explain a modest share of the soil, and only of a few variables.** All 13 together: PFT 8 %, leaf traits
  6 %, PFT + leaf traits 10 %, species 14 %. Five variables carry the signal at new sites (cross-validated, PFT + leaf
  traits): nitrate 27 %, bulk density 18 %, water content 16 %, TOC 12 %, extractable organic C 9 %. pH, microbial C
  and N, ammonium, dissolved organic N, total extractable N, TIC and total N are at most a few percent and about 0 at
  new sites.
- **What the PFT explains and what the leaf traits explain depends on the soil variable:**

  | Soil variable | PFT only | Shared | Leaf traits only | Reading |
  |---|---|---|---|---|
  | Water content | 18 % | 1 % | 1 % | The group, not the leaf (leaf traits alone: 2 %) |
  | Bulk density | 11 % | 9 % | 2 % | Mostly the group |
  | Nitrate | 9 % | 13 % | 9 % | Both, and each adds to the other |
  | TOC | 3 % | 10 % | 2 % | Shared: group and leaf say the same thing |
  | Extractable org. C | 0 % | 12 % | 1 % | Shared: either one is enough |

  - Water content and bulk density follow the vegetation the group stands for (forest against meadow and shrub),
    not the leaf economics.
  - Soil C (TOC, extractable organic C) follows the leaf-economics axis that the PFTs already encode (conifer
    needles: high leaf mass per area and C:N), so the PFT and the leaf traits are interchangeable for it.
  - Nitrate is the one variable where measuring the leaf adds to knowing the group (9 points beyond PFT; leaf N and
    C:N), giving the largest total: 30 % in-sample, 27 % at new sites.
- **The finer groups add little; species overfits.** Fine PFT + tree species adds 1 to 4 points over PFT (water
  content 22 % against 19 %, bulk density 23 % against 19 %). Species reaches 34 to 35 % in-sample for nitrate and
  water content, but at new sites it is below PFT + leaf traits for every soil variable except water content (23 %
  against 16 %), and negative for most of the weak ones.
- **Conclusion:** for the soil, PFT + leaf traits is the useful plant description: it does as well as or better than
  species at new sites with 7 groups and 6 traits. The PFT alone is enough for water content, bulk density and soil C;
  the leaf traits are worth adding for nitrate.

- **Leaf traits and soil are associated, and the association is not a spatial artifact** (374 sites with both sets
  complete and coordinates; figures `soil_covariance/04_leaf_soil_association`, `05_partition_leaf_pft_space`):
  Mantel r 0.21 (Spearman 0.20), RV 0.12, RDA adjusted R2 6 %, all p = 0.001. With space removed
  (13 forward-selected PCNM spatial vectors, or geographic distance for Mantel): partial Mantel 0.21,
  RV 0.11, partial RDA 4 %, all still p = 0.001. Soil is weakly spatially structured (Mantel with geographic distance
  0.05, p = 0.03) and leaf traits are not (0.00). Partition of all 13 soil variables: space alone 11 %, PFT alone 4 %,
  leaf traits and PFT shared 4 %, leaf traits and space shared 1 %, leaf traits alone 1 %; 79 % unexplained. The
  association is real but weak, and almost all of what the leaf traits carry is also carried by the PFT.
- **How much the two sets covary, and what drives it** (co-inertia as the main analysis, regularized and sparse CCA as
  checks; figure `soil_covariance/06_coinertia`, tables `covariation_summary.tsv`, `covariation_drivers.tsv`):
  - **What RV is:** the RV coefficient (Escoufier 1973) is a correlation between two sets of variables measured on
    the same sites, the multivariate analogue of a squared correlation: 0 when the sets share no structure, 1 when the
    sites are arranged identically in both (up to rotation and scaling). It is the total of the leaf-by-soil
    cross-covariance (the 6 x 13 table of covariances between every leaf trait and every soil variable), scaled by
    how much each set covaries within itself. It comes from the co-inertia analysis: co-inertia splits that same total
    into paired axes, so RV says how much the two sets covary and the axes say how that covariation is organized and
    which variables carry it. RV is not a share of variance (0.12 does not mean 12 % of the soil is explained; the RDA
    adjusted R2 gives that share), and it rises with the number of variables and is above 0 even for unrelated sets,
    hence the standardized RV, which says how far the observed value lies above what unrelated sets of this size give.
  - **How much:** RV 0.12 (standardized RV 29, p = 0.001; space removed 0.11, p = 0.001). The shared structure is
    one axis: co-inertia axis 1 holds 93 % of the co-inertia (96 % with space removed), and the paired leaf and soil
    scores on it correlate at 0.53. Regularized CCA gives a first canonical r of 0.63 in-sample and 0.60 at held-out
    sites (0.58 with space removed; p = 0.001 with the shrinkage re-tuned in every permutation).
  - **Leaf drivers:** the leaf-economics axis. Leaf C:N (-0.97) and leaf mass per area (-0.95) against leaf water
    content (0.92) and leaf N (0.92); leaf C weakly (-0.33); d13C not at all. Sparse CCA keeps the same four in
    99 % of bootstraps and never keeps leaf C or d13C.
  - **Soil drivers:** bulk density (0.76) and nitrate (0.52) on the N-rich-leaf side; TOC (-0.76) and extractable
    organic C (-0.69) on the conifer-leaf side. Sparse CCA keeps exactly these four in 100 % of bootstraps. Co-inertia
    also loads dissolved organic N (-0.51), total extractable N (-0.48) and microbial N (-0.36), but sparse CCA keeps
    them in 5 % or less of bootstraps and regularized CCA gives them much smaller values (-0.13 to -0.22): they ride
    on the axis through their correlation with organic C, not as drivers of their own. pH, ammonium, total N, TIC,
    water content and microbial C have intervals that include 0.
  - **Reading:** sites with N-rich, soft leaves (forbs, aspen) have denser soil with more nitrate; sites with tough,
    high C:N leaves (conifers, EcM shrubs) have more soil organic C. Regularized CCA ranks nitrate above bulk density,
    co-inertia the reverse; all three methods agree on the four soil drivers.
- **RDA: how much of the soil the leaf traits explain, and how much of that is beyond the PFT** (figure
  `soil_covariance/06_coinertia_rda` panel b; tables `rda_leaf_soil.tsv`, `rda_leaf_vs_pft_by_variable.tsv`; 374 sites):
  - **Share of the soil:** the 6 leaf traits explain 6 % of all 13 soil variables (adjusted R2), 20 % of nitrate,
    14 % of TOC, 13 % of extractable organic C, 12 % of bulk density and 4 % or less of every other variable.
  - **Beyond the PFT:** most of it is shared with the 7 PFTs. Of the 6 % for all 13, 3.6 points are shared and
    2.0 are leaf traits beyond the PFT. Nitrate is the exception, with 8 of its 20 points beyond the PFT; for TOC,
    extractable organic C and bulk density the leaf traits add only 1 to 2 points beyond the PFT. (For pH and
    ammonium the shared part is slightly negative, so their bars run a little past the total; this is an artifact of
    adjusted R2.)
  - **How many dimensions:** RDA axis 1 explains 4.7 % of the soil variance (p = 0.001) and axis 2 1.2 % (p = 0.014);
    axes 3 to 6 are not significant. This agrees with co-inertia: one main shared axis, plus a weak second one.
  - **Which leaf traits are needed:** forward selection keeps leaf water content (3.9 %), then leaf N (to 4.4 %) and
    d13C (to 4.9 %), against 5.7 % for all 6. Leaf water content, leaf N, C:N and leaf mass per area carry the same
    leaf-economics information, so one or two of them is enough; d13C adds a small independent part, probably the
    weak second axis (on co-inertia axis 2, d13C sits with ammonium). In the marginal tests each trait adds only
    about 0.5 % given the other five (p 0.035 to 0.057), which is the collinearity: no single trait is needed when
    the others are in.

