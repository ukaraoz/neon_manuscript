### ER 2018 NEON sites: predicted class of the machine-learning vegetation map (Falco et al., ESS-DIVE doi:10.15485/1602034)
### at each sampling site, compared with the field identification of the sampled plant.
### Input:  data/ER18/raw/essdive/1602034_veg_classification/Classification_map/Classification_map/
###           Classification_map.tif (1 m, EPSG:32613), Class_code_mapper.csv (pixel code -> class, subclass, type)
###         data/ER18/raw/essdive/1602034_veg_classification/Classification_reference_data/reference_data_veg.csv
###           (the classifier's vegetation reference points: SampleSiteCode -> class, subclass, type)
###         data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv (site latitude, longitude: WGS84)
###         results/plant_grouping/plant_functional_groups.tsv (field vegetation type, species, genus, PFT)
### Method: site latitude/longitude projected to UTM 13N; the map is read (a) at the pixel under the site and (b) as the
###   most frequent vegetation class in the 3 x 3 m window around it (tolerance for GPS offset; ties -> the centre pixel
###   if tied, else the lowest code). The predicted type (Tree / Shrub / Meadow / non vegetation) and genus are compared
###   with the field vegetation type and genus, and with the reference label of the site (427 of the 438 sites are
###   reference points of the classifier, so this agreement is in-sample, not an independent accuracy).
### Output: results/plant_grouping/ml_classification/
###   site_ml_classes.tsv         per site: coordinates, map pixel code, class, subclass, type (pixel and 3 x 3 majority),
###                               reference label, field vegetation type, genus, species, PFT, agreement flags
###   ml_vs_field_type.tsv        cross-table of predicted type (pixel) vs field vegetation type
###   ml_vs_field_summary.tsv     agreement rates
###   01_predicted_classes (.pdf/.png): number of sites per predicted class (map pixel), for the sites with all six leaf
###                               traits (leaf C, N, C:N, d13C, LMA, leaf water content; data/ER18/ER_2018_NEON_leaf-traits.csv),
###                               bars split by the field vegetation type; predicted_class_counts.tsv
### Usage: Rscript scripts/er18_ml_classification_sites.R
suppressPackageStartupMessages({ library(data.table); library(terra); library(ggplot2) })
args = commandArgs(trailingOnly = FALSE); script = sub("^--file=", "", grep("^--file=", args, value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
pk = file.path(repo, "data/ER18/raw/essdive/1602034_veg_classification")
od = file.path(repo, "results/plant_grouping/ml_classification"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
wt = function(d, f) fwrite(d, file.path(od, f), sep = "\t", na = "NA")

r = rast(file.path(pk, "Classification_map/Classification_map/Classification_map.tif"))
cm = fread(file.path(pk, "Classification_map/Classification_map/Class_code_mapper.csv"), data.table = FALSE)
names(cm) = c("class", "subclass", "type", "code")
cm = rbind(cm, data.frame(class = "Unclassified", subclass = "N/A", type = "Unclassified", code = 0L))   # code 0: no class (gaps, outside)
ref = fread(file.path(pk, "Classification_reference_data/reference_data_veg.csv"), data.table = FALSE, encoding = "UTF-8")
names(ref) = sub("^\ufeff", "", names(ref))
soil = fread(file.path(repo, "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv"), data.table = FALSE, check.names = FALSE)
pf = fread(file.path(repo, "results/plant_grouping/plant_functional_groups.tsv"), data.table = FALSE)

s = data.frame(SampleSiteCode = soil$SampleSiteCode, latitude = soil$Latitude, longitude = soil$Longitude)
s = s[!is.na(s$latitude) & !is.na(s$longitude), ]
p = project(vect(s, geom = c("longitude", "latitude"), crs = "EPSG:4326"), crs(r))
xy = crds(p); s$easting = round(xy[, 1], 2); s$northing = round(xy[, 2], 2)
s$code = extract(r, p)[, 2]
# 3 x 3 m window: most frequent vegetation code (codes >= 40), else most frequent code
off = expand.grid(dx = -1:1, dy = -1:1)
W = sapply(seq_len(nrow(off)), function(k) extract(r, cbind(xy[, 1] + off$dx[k], xy[, 2] + off$dy[k]))[, 1])
s$code_3x3 = apply(cbind(s$code, W), 1, function(v) {
  c0 = v[1]; w = v[-1]; w = w[!is.na(w)]; if (!length(w)) return(NA_integer_)
  veg = w[w >= 40]; w = if (length(veg)) veg else w
  tb = table(w); best = as.integer(names(tb)[tb == max(tb)])
  if (!is.na(c0) && c0 %in% best) c0 else min(best) })
s$pixels_same_3x3 = rowSums(W == s$code, na.rm = TRUE)          # of 9, how many share the centre pixel's code
lab = function(code, col) cm[[col]][match(code, cm$code)]
s$ml_class = lab(s$code, "class"); s$ml_subclass = lab(s$code, "subclass"); s$ml_type = lab(s$code, "type")
s$ml_class_3x3 = lab(s$code_3x3, "class"); s$ml_type_3x3 = lab(s$code_3x3, "type")
s$ref_class = ref$Class[match(s$SampleSiteCode, ref$SampleSiteCode)]; s$ref_type = ref$Type[match(s$SampleSiteCode, ref$SampleSiteCode)]
s$is_reference_point = s$SampleSiteCode %in% ref$SampleSiteCode
i = match(s$SampleSiteCode, pf$SampleSiteCode)
s$field_vegetation = pf$vegetation[i]; s$field_genus = pf$genus[i]; s$field_species = pf$species[i]; s$field_pft = pf$pft[i]
tymap = c(Meadow = "Meadow", Shrubs = "Shrub", Trees = "Tree")
s$type_agrees = s$ml_type == tymap[s$field_vegetation]
s$type_agrees_3x3 = s$ml_type_3x3 == tymap[s$field_vegetation]
gen_classes = cm$class[!grepl("general class|^(Water|Snow|Urban|Barren)$", cm$class)]
s$genus_mappable = s$field_genus %in% gen_classes                # field genus is one of the map's genus classes
s$genus_agrees = ifelse(s$genus_mappable, s$ml_class == s$field_genus, NA)
wt(s, "site_ml_classes.tsv")

f = s[!is.na(s$field_vegetation), ]
ct = as.data.frame.matrix(table(field_vegetation = f$field_vegetation, ml_type = factor(f$ml_type, c("Tree", "Shrub", "Meadow", "non vegetation", "Unclassified"))))
wt(data.frame(field_vegetation = rownames(ct), ct, check.names = FALSE), "ml_vs_field_type.tsv")
rate = function(x) round(mean(x, na.rm = TRUE), 3)
sm = data.frame(quantity = c("sites with coordinates", "sites on the map", "sites that are classifier reference points",
                             "sites with a field vegetation type", "type agrees with field (pixel)", "type agrees with field (3 x 3 majority)",
                             "type agrees with field, reference points only (pixel)", "sites whose field genus is a map genus class",
                             "genus agrees (pixel), of those", "map pixel is non vegetation", "map pixel is unclassified (code 0)",
                             "map pixel unclassified, 3 x 3 window classified"),
                value = c(nrow(s), sum(!is.na(s$code)), sum(s$is_reference_point), nrow(f), rate(f$type_agrees), rate(f$type_agrees_3x3),
                          rate(f$type_agrees[f$is_reference_point]), sum(s$genus_mappable), rate(s$genus_agrees), sum(s$ml_type %in% "non vegetation"), sum(s$code %in% 0),
                          sum(s$code %in% 0 & !(s$code_3x3 %in% 0))))
wt(sm, "ml_vs_field_summary.tsv")
print(sm, row.names = FALSE); print(ct)

# ---- 01: predicted classes at the sites with leaf traits ---------------------------------------------------------
leaf = fread(file.path(repo, "data/ER18/ER_2018_NEON_leaf-traits.csv"), data.table = FALSE)
lf = c("Leaf_C_weight_percent", "Leaf_N_weight_percent", "CN", "d13C", "Leaf_LMA_gm2", "Leaf_LWC_per")
has6 = leaf$SampleSiteCode[complete.cases(leaf[, lf])]
d = s[s$SampleSiteCode %in% has6 & !is.na(s$code), ]
d$label = ifelse(is.na(d$ml_subclass) | d$ml_subclass %in% c("N/A", ""), d$ml_class,
                 ifelse(grepl(",", d$ml_subclass), paste(d$ml_class, "spp."), paste(d$ml_class, d$ml_subclass)))
type_order = c("Tree", "Shrub", "Meadow", "non vegetation", "Unclassified")
lev = unique(d[order(match(d$ml_type, type_order), -ave(seq_len(nrow(d)), d$label, FUN = length)), "label"])
d$label = factor(d$label, rev(lev)); d$ml_type = factor(d$ml_type, type_order, c("Tree", "Shrub", "Meadow", "Non-vegetation", "Unclassified"))
d$field_vegetation = factor(d$field_vegetation, c("Trees", "Shrubs", "Meadow"))
cnt = as.data.frame(table(predicted_class = d$label, field_vegetation = d$field_vegetation))
cnt = cnt[cnt$Freq > 0, ]; tot = as.data.frame(table(predicted_class = d$label)); tot = tot[tot$Freq > 0, ]
tot$ml_type = d$ml_type[match(tot$predicted_class, d$label)]          # so each count sits in its own type panel
ctab = merge(cnt, setNames(tot[, 1:2], c("predicted_class", "total")))
wt(ctab[order(-match(ctab$predicted_class, levels(d$label)), ctab$field_vegetation), ], "predicted_class_counts.tsv")
ink = "#191919"; ink2 = "#666666"
veg_col = c(Trees = "#1f5f3a", Shrubs = "#9aab3c", Meadow = "#e2b33a")
p = ggplot(d, aes(y = label, fill = field_vegetation)) + geom_bar(width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(data = tot, aes(y = predicted_class, x = Freq, label = Freq), inherit.aes = FALSE, hjust = -0.25, size = 3.2, colour = ink2) +
  facet_grid(ml_type ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = veg_col, name = "Field vegetation type") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Number of sites", y = NULL, title = sprintf("Predicted map class at the %d sites with all six leaf traits", nrow(d)),
       subtitle = "Machine-learning vegetation map (Falco et al., doi:10.15485/1602034), pixel under each site") +
  theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
    axis.text.y = element_text(face = "italic"), panel.spacing.y = unit(0.6, "lines"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
    strip.placement = "outside", strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
    legend.position = "top", plot.title.position = "plot", axis.line.x = element_line(colour = ink, linewidth = 0.4))
ggsave(file.path(od, "01_predicted_classes.pdf"), p, width = 8.5, height = 7)
ggsave(file.path(od, "01_predicted_classes.png"), p, width = 8.5, height = 7, dpi = 200, bg = "white")
cat(nrow(d), "sites with all six leaf traits and a map class;", nlevels(droplevels(d$label)), "predicted classes\n")
cat("done:", od, "\n")
