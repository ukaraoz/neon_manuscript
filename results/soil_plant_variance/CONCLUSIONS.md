# Do plants explain soil variables? (ER 2018 NEON)

Running conclusions for `scripts/er18_soil_plant_variance.R`; outputs in this folder. Sections are added in the order
questions are asked.

## 1. Whether, and how much, plants explain each soil variable

**Setup.**
- **Soil data:** the 13 soil variables used in the PCA, after QC and transformation
  (`results/soil_variance_pca/soil_qc_transformed.tsv`).
- **Plant data:** each site has one sampled plant. The 404 sites with complete plant information are used for every
  categorization, so the numbers are comparable.
- **Categorizations:**
  - vegetation type (3 groups);
  - taxonomy: family (25), genus (53), species (65);
  - functional type: growth form (5), leaf habit (3), mycorrhizal type (5), N fixation (2), and all four together;
  - measured leaf properties: leaf C, N, C:N, d13C, leaf mass per area, leaf water content.
- **Statistic:** adjusted R2 (share of variance explained, corrected for the number of groups), F test with
  Benjamini-Hochberg q. Cross-validated R2 (10-fold, 20 repeats) checks whether the signal predicts sites not used
  to fit it.
- **Multivariate:** redundancy analysis of all 13 variables together (363 complete sites).
- **Not included:** sampling area, as requested.
- **Caveat:** plant groups are not randomly placed, so what they explain is an association that includes the site
  conditions that select the plants, not a plant effect.

**Figures:**
- `01_plant_variance_explained` (heatmap of adjusted R2);
- `02_adjusted_vs_crossvalidated`;
- `03_species_vs_leaf_partition`.

**Tables:**
- `plant_variance_explained.tsv`, `partition_species_vs_leaf.tsv`, `leaf_d15N_subset.tsv`;
- `categorizations.tsv`, `category_levels.tsv`.

**Answers.**
- **Plants explain a modest share of soil variation overall.** All 13 variables together: species 13 %, genus 13 %,
  family 8 %, functional types together 9 %, leaf properties 6 %, vegetation type 5 %.
- **Five soil variables carry a real plant signal; the rest essentially none.** The signal holds out of sample
  (cross-validated R2, best categorization) for:

  | Soil variable | Adj. R2 (best) | Cross-validated R2 (best) |
  |---|---|---|
  | Nitrate | 34 % (genus, species) | 27 % (genus) |
  | Water content | 36 % (species) | 24 % (species) |
  | Bulk density | 24 % (genus) | 21 % (all four functional) |
  | TOC | 16 % (genus) | 13 % (all four functional) |
  | Extractable organic C | 13 % (most) | 11 % (all four functional) |

  The others carry no real plant signal: microbial C and N, ammonium, total extractable N, dissolved organic N, pH,
  TIC and total N.
  - Some of these reach 5 to 9 % adjusted R2 with genus or species, but their cross-validated R2 is below zero:
    the many small taxonomic groups fit noise.
  - Microbial biomass is not explained by the plant at a site (cross-validated R2 ≤ 0 for every categorization).
  - pH, total N and TIC are also not explained by plants.
- **The resolution needed differs by variable:**
  - **Water content and nitrate need fine taxonomy.** Vegetation type gives 13 to 15 % and genus or species 34 to
    36 %, and the gain survives cross-validation (24 to 27 %). Which species grows there matters, not only
    whether it is meadow, shrub or forest.
  - **Bulk density, TOC and extractable organic C are captured by coarse groups.** The four functional traits do as
    well as species and predict new sites better: cross-validated 21 %, 13 % and 11 %, against 12 %, 6 % and −2 %
    for species. Woody versus herbaceous, leaf habit and mycorrhizal type carry most of it.
  - **N fixation explains almost nothing** (≤ 2 %), although only 17 sites have an N-fixing plant.
  - **Mycorrhizal type is the best single functional trait for nitrate** (22 %): median nitrate is about 1.6 µg/g
    under AM plants (mostly meadow) and 0.4 under ectomycorrhizal plants (116 tree and 72 shrub sites). This fits the known contrast between
    the inorganic N economy of AM plants and the organic N economy of ectomycorrhizal plants.
- **Species identity versus measured leaf properties** (varpart; `03_species_vs_leaf_partition`):
  - **Leaf properties explain TOC and extractable organic C better than species does:** 13 % and 13 % from the leaf
    alone, with almost nothing left to species. The leaf captures what matters for soil C.
  - **For water content, species carries almost everything** (34 % species only, 2 % leaf only).
  - **For nitrate and bulk density, species and leaf each add their own part:** nitrate 16 % species only and 18 %
    leaf only; bulk density 12 % and 10 %. Their overlap is small, so measured leaf chemistry is not simply a proxy
    for species here.
- **Leaf d15N explains 20 % of soil nitrate on its own** (305 sites that have d15N, p < 1e-16).
  - Adding it raises the leaf-property R2 for nitrate from 23 % to 36 %, and for pH from 7 % to 13 %.
  - High plant d15N is the classic sign of an open, nitrifying N cycle, so this is expected.
  - d15N is left out of the main leaf set only because 101 sites lack it.
- **Data caveat:** leaf habit, mycorrhizal type and N fixation come from `ER_2018_NEON_plant-traits.tsv`
  (`make_er18_plant_traits.R`, FungalRoot and USDA). That table is not yet reviewed, and many mycorrhizal types are
  assigned at the family level.
