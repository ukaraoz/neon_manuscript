### ER18 leaf data: check the repo's leaf traits against the published ESS-DIVE packages
###
### Compared:
###   repo        data/ER18/raw/NEON_LeafTraits_master_11.28.2023.csv (source of data/ER18/ER_2018_NEON_leaf-traits.csv)
###   1631278     Site-level foliar C, N, d13C (doi:10.15485/1631278): CN_Results_Foliar.csv
###   1618132     Leaf mass per area and leaf water content (doi:10.15485/1618132): lma_site_samples.csv (tree and
###               shrub sites, one sample per site) and lma_meadow_area_samples.csv (meadow species, one sample per
###               sampling area and species)
###   1618130     Plot locations and species cover (doi:10.15485/1618130): fractional_cover.csv, used to test whether
###               the repo's meadow LMA/LWC are cover-weighted means of the meadow species values
### Files downloaded from ESS-DIVE into data/ER18/raw/essdive/<package>/.
### Output: results/plant_functional_groups/ml_classification/leaf_data_check/ (comparison tables)
suppressPackageStartupMessages(library(data.table))
repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"; setwd(repo)
E = "data/ER18/raw/essdive"; out = "results/plant_functional_groups/ml_classification/leaf_data_check"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
wt = function(d, f) fwrite(d, file.path(out, f), sep = "\t", na = "NA")
ours = fread("data/ER18/raw/NEON_LeafTraits_master_11.28.2023.csv")
cn = fread(file.path(E, "1631278_foliar_cn/CN_Results_Foliar.csv"))
ls = fread(file.path(E, "1618132_lma/lma_site_samples.csv"))
lm = fread(file.path(E, "1618132_lma/lma_meadow_area_samples.csv")); lm[, SampleArea := trimws(SampleArea)]
fc = fread(file.path(E, "1618130_site_cover/fractional_cover.csv"))[, 1:5]

cmp = function(a, b, tol) { d = a - b; ok = !is.na(a) & !is.na(b)
  data.frame(both = sum(ok), identical = sum(abs(d[ok]) < tol), differ = sum(abs(d[ok]) >= tol), max_abs_diff = max(abs(d[ok])),
             r = cor(a[ok], b[ok]), repo_only = sum(!is.na(a) & is.na(b)), essdive_only = sum(is.na(a) & !is.na(b))) }
# C, N, d13C (all vegetation types)
m1 = merge(ours[, .(SampleSiteCode, Vegetation.Type, N = Leaf_N_weight_percent, C = Leaf_C_weight_percent, d13C, CN)],
           cn[, .(SampleSiteCode, N_ed = N_weight_percent, C_ed = C_weight_percent, d13C_ed = d13C)], by = "SampleSiteCode", all = TRUE)
in_set = m1$SampleSiteCode %in% ours$SampleSiteCode
# LMA, LWC: tree and shrub sites (site samples)
m2 = merge(ours[Vegetation.Type != "Meadow", .(SampleSiteCode, Vegetation.Type, LMA = Leaf_LMA_gm2, LWC = Leaf_LWC_per)],
           ls[, .(SampleSiteCode, LMA_ed = LMA_gm2, LWC_ed = `LWC_%`)], by = "SampleSiteCode", all.x = TRUE)
# meadow: cover-weighted mean of the sampling area's species values (repo derivation is not documented)
lmx = unique(rbind(lm[, .(LMA = mean(`LMA (g/m2)`), LWC = mean(`LWC (%)`)), by = .(SamplingArea = SampleArea, CoverCode = SpeciesCode)],
                   lm[OldCode != "", .(SamplingArea = SampleArea, CoverCode = OldCode, LMA = `LMA (g/m2)`, LWC = `LWC (%)`)]), by = c("SamplingArea", "CoverCode"))
x = merge(fc, lmx, by = c("SamplingArea", "CoverCode"))
cw = x[, .(LMA_ed = sum(FractionalCover * LMA) / sum(FractionalCover), LWC_ed = sum(FractionalCover * LWC) / sum(FractionalCover)), by = SampleSiteCode]
m3 = merge(ours[Vegetation.Type == "Meadow", .(SampleSiteCode, LMA = Leaf_LMA_gm2, LWC = Leaf_LWC_per)], cw, by = "SampleSiteCode", all.x = TRUE)

summ = rbind(
  cbind(variable = "Leaf N (%)", sites = "all", cmp(m1$N[in_set], m1$N_ed[in_set], 0.005)),
  cbind(variable = "Leaf C (%)", sites = "all", cmp(m1$C[in_set], m1$C_ed[in_set], 0.005)),
  cbind(variable = "Leaf d13C", sites = "all", cmp(m1$d13C[in_set], m1$d13C_ed[in_set], 0.005)),
  cbind(variable = "LMA (g/m2)", sites = "trees and shrubs", cmp(m2$LMA, m2$LMA_ed, 0.1)),
  cbind(variable = "LWC (%)", sites = "trees and shrubs", cmp(m2$LWC, m2$LWC_ed, 0.1)),
  cbind(variable = "LMA (g/m2)", sites = "meadow, vs cover-weighted species mean", cmp(m3$LMA, m3$LMA_ed, 0.01)),
  cbind(variable = "LWC (%)", sites = "meadow, vs cover-weighted species mean", cmp(m3$LWC, m3$LWC_ed, 0.01)))
wt(cbind(summ[, 1:5], max_abs_diff = round(summ$max_abs_diff, 3), r = round(summ$r, 4), summ[, 8:9]), "leaf_data_comparison.tsv")
wt(m1[in_set & (abs(N - N_ed) >= 0.005 | abs(C - C_ed) >= 0.005 | abs(d13C - d13C_ed) >= 0.005 | is.na(N) != is.na(N_ed))], "cn_differences.tsv")
wt(m2[is.na(LMA) | is.na(LMA_ed) | abs(LMA - LMA_ed) >= 0.1], "lma_tree_shrub_differences.tsv")
wt(m3[, .(SampleSiteCode, LMA, LMA_cwm = round(LMA_ed, 2), LWC, LWC_cwm = round(LWC_ed, 2))], "meadow_lma_vs_cover_weighted.tsv")
wt(data.table(SampleSiteCode = setdiff(cn$SampleSiteCode, ours$SampleSiteCode)), "essdive_sites_not_in_repo.tsv")
cat(sprintf("repo CN / (C/N): %.4f to %.4f (14.007/12.011 = %.4f, i.e. molar C:N)\n",
            min(ours$CN / (ours$Leaf_C_weight_percent / ours$Leaf_N_weight_percent), na.rm = TRUE),
            max(ours$CN / (ours$Leaf_C_weight_percent / ours$Leaf_N_weight_percent), na.rm = TRUE), 14.0067 / 12.011))
print(summ)
