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
- PFT (7), fine PFT (11);
- family (25), genus (56), species (68).

All resolutions are compared on the same 432 sites.

**Figures:** `01_leaf_traits_by_resolution`, `02_leaf_trait_pca_by_pft`, `03_crossvalidated_by_resolution`.

**Results.**
- **The 7 PFTs capture most of what species identity explains.** For the 6 leaf traits together: PFT 61 %, species
  72 %, against 46 to 47 % for vegetation type or growth form. Going from 4 growth forms to 7 PFTs gains 14 points;
  going from 7 PFTs to 68 species gains 11 more.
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
- **The PCA shows one dominant split.** Evergreen conifers separate completely on the first axis (61 % of
  variance), with high leaf mass per area and high C:N. The other six groups overlap along a gradient: forbs, N-fixers
  and graminoids at the high leaf N and water content end; aspen, EcM shrubs and AM shrubs in the middle. Aspen sits
  highest on leaf C and d13C.
- **Conclusion:** the 7-group PFT is a good resolution for leaf economics. It is the coarsest grouping that explains
  nearly as much as species for leaf mass per area, C:N, water content and N. It doesn't capture d13C, which is
  species-specific.
- **Next step:** test whether the PFTs, compared with species, explain the microbial (or soil) data about as well.
  That comparison is outside this workflow.
