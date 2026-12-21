### ER 2018 NEON soil physical-chemical data: QC, variance analysis, PCA and dimensionality reduction
### Input:  data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv (make_er18_soil_table.R), 438 sites
###         data/ER18/ER_2018_NEON_leaf-traits.csv (Vegetation.Type and Collection.Date per site)
###         data/ER18/ER_2018_NEON_variables.tsv (variable-class and variable-derived of the soil variables)
### Output: results/soil_variance_pca/ (tables .tsv, figures .pdf and .png, run.source.json); soil_qc_transformed.tsv holds
###         the 13 analysis variables after QC and transformation, one row per site, for er18_soil_plant_variance.R
###
### 1. QC (qc_flags.tsv lists every flag and every value changed, with the reason)
###    set to NA (physically impossible):
###      - volumetric water content < 0, > 1, or above total porosity (1 - bulk density / 2.65) + 0.02
###      - total soil N < 0.05 % (one site, 436-ER18, 0.016 %, TOC / N 177; next lowest N is ~0.12 %). A TOC / N rule is
###        not used: at 088 and 389 the ratio is high because TOC is very high, not because N is low.
###    flagged, values kept:
###      - ext_N_high_group: total extractable N > 45 ug/g. The values split into ~350 sites near 19 and ~67 sites at
###        55-190 with almost none between 30 and 50; the excess is all organic N (extract C:N 1.2 vs 3.3) and comes in
###        runs of consecutive site numbers. Kept in the analysis and tested in step 5 (lab batch or real?).
###      - TIC at pH < 6 above 0.5 %: carbonate cannot persist in acid soils; TIC does not follow pH (rho ~ 0.06) and
###        rises with TOC, so it probably holds thermally stable organic C (e.g. charcoal) from the DIN 19539 900 C
###        step. TIC is kept under its own name; read it with this caveat.
###      - TOC / loss on ignition < 0.2 or > 1 (organic matter is ~50 % C, so TOC ~ 0.5 x LOI). LOI is left out of the
###        analysis: it comes from a separate (2022) subsample and pretreatment, and TOC exceeds 0.75 x LOI at 110 sites.
###      - microbial biomass C:N < 2 (not possible for cells; probably failed biomass C). The ratio itself is not
###        analysed: it is microbial biomass C / N at every site (derived).
###      - ammonium > 20 ug/g (one site, 322-ER18, 51 ug/g; next highest 15): kept as a possible hotspot.
###      - nitrate or ammonium = 0 (below detection): kept, and offset before the log transform.
###    Data availability: 01_data_availability.pdf/.png and data_availability.tsv show, for every site with at least one
###    soil value, which of the 20 soil measurement variables are present, missing, or removed by QC; variables are
###    grouped by dictionary class, derived ones are marked "(derived)", and those used in the PCA are marked "*".
###    QC plot: 02_qc_boxplots.pdf/.png, all variables side by side in one row (classes separated by a gap, class name
###    over its first panel), each with its own y axis titled with the variable name; each panel
###    is one box of all sites (box = quartiles, whiskers 1.5 IQR) over every site's value (grey); flagged (kept,
###    triangles) and removed (crosses) values are coloured by the reason, which the panel legend lists with counts;
###    dashed lines are the QC thresholds. Skewed variables are on a log axis (zeros drawn at half the smallest
###    positive value, noted in the panel title). The issue found for each variable is listed in qc_issues.tsv.
###    Figures are numbered in the order they are made: 01 data availability, 02 QC boxplots, 02b histograms of every
###    soil variable (raw values before QC, linear axes), 03 onward the analysis.
### 2. Variables (13 measured or not derived from other analysed ones):
###      bulk density, water content, microbial biomass C and N, extractable organic C, total extractable N,
###      nitrate, ammonium, dissolved organic N, pH, TOC, TIC, total N.
###    DNA yield is left out: it is a lab extraction yield rather than a soil property, and 10 sites are near zero
###    (< 0.7 ng/ul, possibly failed extractions).
###    Left out: TC (= TOC + TIC), TOC400 and ROC (TOC = TOC400 + ROC), dissolved inorganic N (= nitrate + ammonium),
###    microbial biomass C:N (= C / N), loss on ignition (see above). Dissolved organic N = total extractable N - DIN,
###    so it is strongly correlated with total extractable N; both are kept as asked.
###    Transform: log10 for the right-skewed variables (all but bulk density and pH; nitrate and ammonium as
###    log10(x + half their smallest positive value)), then each variable scaled to mean 0, sd 1.
### 3. Variance analysis
###    univariate: for each variable, the share of its variance explained by sampling area only, by vegetation type
###      only, by both jointly (shared), and unexplained; adjusted R2 fractions as in vegan::varpart; all sites with
###      the variable present.
###    multivariate: vegan::varpart and PERMANOVA (vegan::adonis2, Euclidean distance, by = "margin", 999
###      permutations) on the complete-case standardised matrix.
### 4. PCA (prcomp on the standardised matrix, complete cases): variance per component, parallel analysis
###    (components whose eigenvalue beats the 95th percentile of 500 column-permuted data sets), loadings, scores.
###    Robust check: PCA of the MCD robust correlation matrix (robustbase::covMcd); Tucker congruence of its loadings
###    with the classical ones and the sites the MCD fit marks as outlying (robust distance > chi2 0.975 quantile).
###    Organic soils (TOC > 20 %, 12 sites; real but extreme): organic_soils_check.tsv reports whether the MCD fit marks
###    them as outlying, and the Tucker congruence of PC1-3 with a classical PCA run without them.
###    t-SNE (Rtsne, perplexity 30, seed 1) as a non-linear view of the same matrix.
### 5. Test of ext_N_high_group: (a) association with collection date and with sampling area (Fisher test);
###    (b) whether the high values are predicted by the other variables: total extractable N is regressed on extractable
###    organic C, nitrate, ammonium, microbial biomass N, TOC and N in the normal group, and the high group's residuals
###    are compared with that fit; (c) difference in each other variable between the groups (Wilcoxon);
###    (d) PERMANOVA term for the group after area and vegetation, with and without the two extractable-N variables.
### 6. Sensitivity to missing data: the main analyses use complete cases. As a check, sites missing at most 2 of the
###    variables are filled by iterative PCA imputation (standardised data, the components kept in step 4), and the
###    PCA, varpart and PERMANOVA are rerun; sensitivity_imputation.tsv compares the two (variance per component,
###    Tucker congruence of loadings, R2 of each term). Imputed values are used only for this check.
### Usage: Rscript scripts/er18_soil_variance_pca.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inputs = c(soil = "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv", leaf = "data/ER18/ER_2018_NEON_leaf-traits.csv",
           dictionary = "data/ER18/ER_2018_NEON_variables.tsv")
out_dir = file.path(repo, "results/soil_variance_pca"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
wt = function(d, f) fwrite(d, file.path(out_dir, f), sep = "\t", na = "NA")

# chart styling (static figures, light surface): categorical slots 1-3 of the reference palette, neutral grey for
# "unexplained"/background, text inks #191919 / #666666, recessive grid
pal3 = c("#257de0", "#f47230", "#00b894"); grey_bg = "#c8c8c8"; ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
  strip.text = element_text(colour = ink, face = "bold"), legend.position = "top", plot.title.position = "plot"))
save_fig = function(p, name, w, h) { ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }

# ---- data -----------------------------------------------------------------------------------------------------
soil = fread(file.path(repo, inputs["soil"]), data.table = FALSE, check.names = FALSE)
leaf = fread(file.path(repo, inputs["leaf"]), data.table = FALSE, check.names = FALSE)
soil$veg = leaf$Vegetation.Type[match(soil$SampleSiteCode, leaf$SampleSiteCode)]
soil$date = leaf$Collection.Date[match(soil$SampleSiteCode, leaf$SampleSiteCode)]
soil$area = soil[["Sampling Area"]]
vars = c(bd = "Soil Bulk Density", vwc = "Soil Volumetric Water Content", mbc = "Soil Microbial Biomass C",
         mbn = "Soil Microbial Biomass N", doc = "Soil Total Extractable Organic C",
         tn_ext = "Soil Total Extractable N", no3 = "Soil Extractable Nitrate", nh4 = "Soil Extractable Ammonium",
         don = "Soil Dissolved Organic N", ph = "Soil pH", toc = "Soil TOC", tic = "Soil TIC", n = "Soil N")
short = c(bd = "Bulk density", vwc = "Water content", mbc = "Microbial C", mbn = "Microbial N",
          doc = "Extractable org. C", tn_ext = "Total extractable N", no3 = "Nitrate", nh4 = "Ammonium",
          don = "Dissolved org. N", ph = "pH", toc = "TOC", tic = "TIC", n = "Total N")
stopifnot(all(vars %in% names(soil)))
X = setNames(soil[, vars], names(vars)); rownames(X) = soil$SampleSiteCode

# ---- 1. QC -----------------------------------------------------------------------------------------------------
qc = list()
flag = function(sites, variable, value, rule, action) if (length(sites))
  qc[[length(qc) + 1]] <<- data.frame(SampleSiteCode = unname(sites), variable = unname(variable), value = unname(value), rule = rule, action = action)
por = 1 - X$bd / 2.65
w = which(X$vwc < 0 | X$vwc > 1 | (!is.na(por) & X$vwc > por + 0.02))
flag(rownames(X)[w], vars["vwc"], X$vwc[w], "water content < 0, > 1, or above porosity (1 - BD/2.65)", "set to NA")
X$vwc[w] = NA
w = which(X$n < 0.05)
flag(rownames(X)[w], vars["n"], X$n[w], "total N < 0.05 %", "set to NA"); X$n[w] = NA
soil$ext_N_high_group = X$tn_ext > 45
w = which(soil$ext_N_high_group)
flag(rownames(X)[w], vars["tn_ext"], X$tn_ext[w], "total extractable N > 45 ug/g (high group)", "kept; tested in step 5")
w = which(X$tic > 0.5 & X$ph < 6)
flag(rownames(X)[w], vars["tic"], X$tic[w], "TIC > 0.5 % at pH < 6 (unlikely carbonate)", "kept")
r = soil[["Soil TOC"]] / soil[["Soil OM loss on ignition"]]; w = which(r < 0.2 | r > 1)
flag(rownames(X)[w], "Soil TOC / Soil OM loss on ignition", round(r[w], 3), "TOC / LOI < 0.2 or > 1", "kept; LOI not analysed")
w = which(soil[["Soil Microbial Biomass C:N"]] < 2)
flag(rownames(X)[w], "Soil Microbial Biomass C:N", soil[["Soil Microbial Biomass C:N"]][w], "microbial C:N < 2", "kept; ratio not analysed")
w = which(X$nh4 > 20)
flag(rownames(X)[w], vars["nh4"], X$nh4[w], "ammonium > 20 ug/g", "kept")
for (k in c("no3", "nh4")) { w = which(X[[k]] == 0); flag(rownames(X)[w], vars[k], 0, "zero (below detection)", "kept; log offset") }
qc = do.call(rbind, qc); wt(qc, "qc_flags.tsv")

# data availability: all 20 soil measurement variables, sites with at least one value
dict = fread(file.path(repo, inputs["dictionary"]), data.table = FALSE, check.names = FALSE, quote = "", na.strings = "")
dict = dict[dict[["variable-source"]] == "biogeochemical", ]
stopifnot(nrow(dict) == 20, all(dict[["variable-new"]] %in% names(soil)))
allv = dict[["variable-new"]]
has_any = rowSums(!is.na(soil[, allv])) > 0
removed = qc[qc$action == "set to NA", c("SampleSiteCode", "variable")]
av = expand.grid(SampleSiteCode = soil$SampleSiteCode[has_any], variable = allv, stringsAsFactors = FALSE)
av$status = ifelse(is.na(soil[cbind(match(av$SampleSiteCode, soil$SampleSiteCode), match(av$variable, names(soil)))]), "Missing", "Measured")
av$status[paste(av$SampleSiteCode, av$variable) %in% paste(removed$SampleSiteCode, removed$variable)] = "Removed by QC"
lab_of = setNames(paste0(sub("^Soil ", "", allv), ifelse(is.na(dict[["variable-derived"]]), "", " (derived)"),
                         ifelse(allv %in% vars, " *", "")), allv)
av$label = factor(lab_of[av$variable], levels = rev(lab_of))
av$class = factor(dict[["variable-class"]][match(av$variable, allv)], levels = unique(dict[["variable-class"]]))
av$area = soil$area[match(av$SampleSiteCode, soil$SampleSiteCode)]
av$veg = factor(soil$veg[match(av$SampleSiteCode, soil$SampleSiteCode)], levels = c("Meadow", "Shrubs", "Trees"))
av$site = factor(av$SampleSiteCode, levels = sort(unique(av$SampleSiteCode)))
wt(dcast(as.data.table(av), SampleSiteCode ~ variable, value.var = "status")[, c("SampleSiteCode", allv), with = FALSE],
   "data_availability.tsv")
cs = 0.11                                                    # cell size (inches): square cells
pan = as.data.frame(table(area = av$area[av$variable == allv[1]], veg = av$veg[av$variable == allv[1]]))
pan = pan[pan$Freq > 0, ]; pan = pan[order(pan$area, pan$veg), ]      # panel order of facet_nested
gap = ifelse(pan$area[-1] == pan$area[-nrow(pan)], 0, 4)              # no gap between vegetation types, 4 pt between areas
nrow_cls = as.vector(table(dict[["variable-class"]])[levels(av$class)])
sep = unique(av[, c("area", "veg", "class")])                         # thin line at the left edge of every vegetation
sep = sep[as.integer(sep$veg) != ave(as.integer(sep$veg), sep$area, FUN = min), ]   # panel after the first in its area
# vertical line that overhangs its panel by `ext` points above and below without changing the axis range, so that
# with clip off the lines of stacked blocks meet across the 4 pt gaps between blocks
GeomVlineExt = ggproto("GeomVlineExt", GeomVline,
  draw_panel = function(data, panel_params, coord, ext = 2.5) {
    d = coord$transform(transform(data, x = xintercept, y = 0), panel_params)
    grid::segmentsGrob(d$x, unit(0, "npc") - unit(ext, "pt"), d$x, unit(1, "npc") + unit(ext, "pt"),
                       default.units = "native", gp = grid::gpar(col = d$colour, lwd = d$linewidth * .pt, lineend = "butt")) })
p = ggplot(av, aes(site, label, fill = status)) + geom_tile(colour = "white", linewidth = 0.1) +
  layer(geom = GeomVlineExt, stat = "identity", position = "identity", data = transform(sep, xintercept = 0.5),
        mapping = aes(xintercept = xintercept), inherit.aes = FALSE, show.legend = FALSE,
        params = list(colour = "black", linewidth = 0.35, ext = 2.5)) +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = c(Measured = pal3[1], Missing = "#ececec", `Removed by QC` = pal3[2]), name = NULL) +
  ggh4x::facet_nested(class ~ area + veg, scales = "free", space = "free", switch = "y",
                      nest_line = element_line(colour = ink, linewidth = 0.9)) +
  ggh4x::force_panelsizes(cols = unit(pan$Freq * cs, "in"), rows = unit(nrow_cls * cs, "in")) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "SampleSiteCode", y = NULL,
       title = sprintf("Soil data availability: %d sites with at least one value, 20 variables", sum(has_any))) +
  theme(panel.grid = element_blank(), strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"),
        strip.text.x = element_text(size = 7, margin = margin(2, 0, 2, 0)), axis.text.x = element_text(angle = 90, vjust = 0.5, size = 5),
        axis.text.y = element_text(size = 7), panel.spacing.x = unit(gap, "pt"), panel.spacing.y = unit(4, "pt"))
fig_w = sum(pan$Freq) * cs + sum(gap) / 72 + 3.4; fig_h = 20 * cs + 4 * 4 / 72 + 2.2
ggsave(file.path(out_dir, "01_data_availability.pdf"), p, width = fig_w, height = fig_h, limitsize = FALSE)
ggsave(file.path(out_dir, "01_data_availability.png"), p, width = fig_w, height = fig_h, dpi = 150, bg = "white", limitsize = FALSE)

# ---- QC plot: one page, a boxplot panel per soil variable, grouped by variable class ---------------------------------------
V = function(n) soil[[n]]
toc_loi = V("Soil TOC") / V("Soil OM loss on ignition")
# per variable: issue text, extra informational flags (site logical, reason), reference lines, log axis
spec = list(
  "Soil Bulk Density" = list(log = FALSE, ref = c(0.2), issue = "Plausible. Sites below 0.2 g/cm3 are organic soils (loss on ignition 49-72 %); density falls as organic matter rises.",
                             info = list(list(V("Soil Bulk Density") < 0.2, "bulk density < 0.2 (organic soil)"))),
  "Soil Volumetric Water Content" = list(log = FALSE, ref = c(0, 1), issue = "Below 0, above 1, or above total porosity (1 - BD/2.65) is impossible: 4 values removed."),
  "Soil Microbial Biomass C" = list(log = TRUE, issue = "Range normal, but where microbial C:N < 2 biomass C is probably a failed measurement (flagged, kept)."),
  "Soil Microbial Biomass N" = list(log = TRUE, issue = "Plausible."),
  "Soil Microbial Biomass C:N" = list(log = TRUE, ref = c(2, 3), issue = "Derived (C / N). Below 3 (32 sites) is unlikely and below 2 (flagged) impossible for microbial cells."),
  "Soil DNA Yield" = list(log = TRUE, ref = c(0.7), issue = "Lab extraction yield; left out of the analysis. Sites below 0.7 ng/ul may be failed extractions.",
                          info = list(list(V("Soil DNA Yield") < 0.7, "DNA yield < 0.7 (possible failed extraction)"))),
  "Soil Total Extractable Organic C" = list(log = TRUE, issue = "Plausible; always below 2 % of soil organic C."),
  "Soil Total Extractable N" = list(log = TRUE, ref = c(45), issue = "Two groups with a gap at 30-50: the high group (> 45, flagged) is not explained by the other variables and clusters by date - likely a lab batch."),
  "Soil Extractable Nitrate" = list(log = TRUE, issue = "Plausible. Zeros are below detection (flagged; drawn at half the smallest positive value)."),
  "Soil Extractable Ammonium" = list(log = TRUE, ref = c(20), issue = "Plausible. Zeros below detection; one spike (322-ER18, 51 ug/g, ~25x the median) flagged and kept."),
  "Soil Dissolved Inorganic N" = list(log = TRUE, issue = "Derived (nitrate + ammonium); carries the ammonium spike at 322-ER18."),
  "Soil Dissolved Organic N" = list(log = TRUE, ref = c(45), issue = "Derived (total extractable N - inorganic N); carries the high extractable-N group (flagged)."),
  "Soil pH" = list(log = FALSE, issue = "Plausible for montane soils."),
  "Soil TOC400" = list(log = TRUE, issue = "Plausible; part of TOC, not analysed separately."),
  "Soil ROC" = list(log = TRUE, issue = "Plausible; zeros at 10 sites (flagged). Part of TOC, not analysed separately.",
                    info = list(list(V("Soil ROC") == 0, "ROC = 0"))),
  "Soil TIC" = list(log = TRUE, ref = c(0.5), issue = "Probably not carbonate: does not follow pH; above 0.5 % at pH < 6 (flagged) carbonate cannot persist. Kept under its own name."),
  "Soil TOC" = list(log = TRUE, ref = c(20), issue = "Derived (TOC400 + ROC). Flagged where TOC / loss on ignition < 0.2 or > 1 (organic matter is ~50 % C); above 20 % are organic soils.",
                    info = list(list(toc_loi < 0.2, "TOC / loss on ignition < 0.2"), list(toc_loi > 1, "TOC / loss on ignition > 1 (TOC above OM)"))),
  "Soil TC" = list(log = TRUE, issue = "Derived (TOC + TIC); not analysed."),
  "Soil N" = list(log = TRUE, ref = c(0.05), issue = "Plausible except 436-ER18 (0.016 %, TOC/N 177; next lowest 0.11 %): removed."),
  "Soil OM loss on ignition" = list(log = TRUE, issue = "Not analysed: separate 2022 subsample; disagrees with TOC (flagged where TOC / LOI < 0.2 or > 1).",
                                    info = list(list(toc_loi < 0.2, "TOC / loss on ignition < 0.2"), list(toc_loi > 1, "TOC / loss on ignition > 1 (TOC above OM)"))))
stopifnot(setequal(names(spec), allv))
# qc_flags.tsv rows that belong to each plotted variable
qc_var = split(qc, qc$variable)
# QC rows of another variable shown on this one, with the reason as it applies here
also = list("Soil Microbial Biomass C" = c("Soil Microbial Biomass C:N" = "microbial C:N < 2 (biomass C likely failed)"),
            "Soil Dissolved Organic N" = c("Soil Total Extractable N" = "total extractable N > 45 (high group)"))
unit_of = setNames(dict[["variable-unit"]], allv)
porosity = 1 - V("Soil Bulk Density") / 2.65
L = list(); R = list(); issues = list(); log_of = c(); ytitle_of = c(); stats_of = c()
for (k in seq_along(allv)) {
  v = allv[k]; sp = spec[[v]]
  d = data.frame(SampleSiteCode = soil$SampleSiteCode, value = V(v))[has_any, ]
  d = d[!is.na(d$value), ]; d$reason = NA_character_; d$status = "OK"
  rows = qc_var[[v]]
  if (!is.null(rows)) for (i in seq_len(nrow(rows))) {
    j = match(rows$SampleSiteCode[i], d$SampleSiteCode); if (is.na(j) || !is.na(d$reason[j])) next
    rs = rows$rule[i]
    if (v == "Soil Volumetric Water Content")                  # say which of the three limits was crossed
      rs = with(d[j, ], if (value < 0) "water content < 0" else if (value > 1) "water content > 1" else "water content > porosity (1 - BD/2.65)")
    d$reason[j] = rs; d$status[j] = if (rows$action[i] == "set to NA") "Removed by QC" else "Flagged (kept)"
  }
  for (a in names(also[[v]])) { ra = qc_var[[a]]; j = match(ra$SampleSiteCode, d$SampleSiteCode); j = j[!is.na(j) & is.na(d$reason[j])]
    d$reason[j] = also[[v]][[a]]; d$status[j] = "Flagged (kept)" }
  for (inf in sp$info) { j = match(soil$SampleSiteCode[which(inf[[1]])], d$SampleSiteCode); j = j[!is.na(j) & is.na(d$reason[j])]
    d$reason[j] = inf[[2]]; d$status[j] = "Flagged (kept)" }
  zero_note = ""
  if (isTRUE(sp$log)) { pos = d$value[d$value > 0]; z = d$value <= 0
    if (any(z)) { d$value[z] = min(pos) / 2; zero_note = sprintf("\n%d zeros drawn at %s", sum(z), signif(min(pos) / 2, 2)) } }
  u = unit_of[[v]]
  pn = sprintf("%s%s%s\n%d sites\n%d flagged, %d removed%s", sub("^Soil ", "", v),
               if (!is.na(u) && nzchar(u)) paste0(" (", u, ")") else "", if (!is.na(dict[["variable-derived"]][k])) ", derived" else "",
               nrow(d), sum(d$status == "Flagged (kept)"), sum(d$status == "Removed by QC"), zero_note)
  ytitle_of[pn] = paste(strwrap(sprintf("%s%s%s", sub("^Soil ", "", v), if (!is.na(u) && nzchar(u)) paste0(" (", u, ")") else "",
                                         if (!is.na(dict[["variable-derived"]][k])) ", derived" else ""), 24), collapse = "\n")
  stats_of[pn] = sprintf("%d sites\n%d flagged, %d removed%s", nrow(d), sum(d$status == "Flagged (kept)"), sum(d$status == "Removed by QC"),
                         if (nzchar(zero_note)) sub("^\n", "\n", zero_note) else "\n")
  d$panel = pn; d$variable = v; d$class = as.character(dict[["variable-class"]][k]); L[[k]] = d; log_of[pn] = isTRUE(sp$log)
  if (length(sp$ref)) R[[k]] = data.frame(panel = pn, y = sp$ref)
  issues[[k]] = data.frame(variable = v, n_sites = nrow(d), n_flagged = sum(d$status == "Flagged (kept)"),
                           n_removed = sum(d$status == "Removed by QC"),
                           reasons = paste(names(table(d$reason)), table(d$reason), sep = ": ", collapse = "; "),
                           thresholds = paste(sp$ref, collapse = ", "), issue = sp$issue)
}
L = do.call(rbind, L); R = do.call(rbind, R)
fwrite(do.call(rbind, issues), file.path(out_dir, "qc_issues.tsv"), sep = "\t")
fwrite(L[L$status != "OK", c("SampleSiteCode", "variable", "value", "status", "reason")], file.path(out_dir, "qc_flagged_values.tsv"), sep = "\t")
panel_lv = unique(L$panel); L$panel = factor(L$panel, panel_lv)
mk_panel = function(pn, ttl = " ") {     # ttl: class name over the first panel of each class                # one variable: one box of all sites; flagged and removed values by reason
  Lc = L[L$panel == pn, ]; Rc = R[!is.na(R$panel) & R$panel == pn, ]; fl = Lc[Lc$status != "OK", ]
  if (nrow(fl)) {                         # legend label: reason, count, kept or removed
    tab = aggregate(SampleSiteCode ~ reason + status, fl, length)
    tab = tab[order(-tab$SampleSiteCode), ]
    tab$lab = sapply(sprintf("%s: %d %s", tab$reason, tab$SampleSiteCode, ifelse(tab$status == "Removed by QC", "removed", "flagged, kept")),
                     function(x) paste(strwrap(x, 22), collapse = "\n"))
    fl$lab = factor(tab$lab[match(paste(fl$reason, fl$status), paste(tab$reason, tab$status))], tab$lab)
    cols = setNames(c(pal3, "#191919")[seq_len(nrow(tab))], tab$lab)
    shp = setNames(ifelse(tab$status == "Removed by QC", 4, 17), tab$lab)
  }
  ggplot(Lc, aes(0, value)) +
    { if (nrow(Rc)) geom_hline(data = Rc, aes(yintercept = y), linetype = "22", colour = ink2, linewidth = 0.4) } +
    geom_jitter(data = Lc[Lc$status == "OK", ], width = 0.3, height = 0, size = 1.1, colour = "#b4b4b4", stroke = 0, seed = 1) +
    geom_boxplot(aes(group = 1), width = 0.55, linewidth = 0.35, colour = ink, fill = NA, outliers = FALSE, staplewidth = 0.3) +
    { if (nrow(fl)) geom_point(data = fl, aes(colour = lab, shape = lab),
                               position = position_jitter(width = 0.3, height = 0, seed = 2), size = 2.6, stroke = 1) } +
    { if (nrow(fl)) list(scale_colour_manual(values = cols, name = NULL), scale_shape_manual(values = shp, name = NULL)) } +
    { if (log_of[[pn]]) scale_y_log10() } +
    scale_x_continuous(limits = c(-0.45, 0.45), breaks = NULL) +
    labs(x = NULL, y = ytitle_of[[pn]], subtitle = stats_of[[pn]], title = ttl) +
    { if (!nrow(fl)) annotate("text", x = -0.42, y = Inf, label = "no values flagged", hjust = 0, vjust = 1.4, size = 3.6, colour = ink2) } +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          axis.text.y = element_text(size = 11, colour = ink), legend.position = "bottom", legend.justification = "left",
          legend.text = element_text(size = 10.5, lineheight = 0.9, colour = ink), legend.key.size = unit(12, "pt"), legend.margin = margin(0, 0, 0, 0),
          panel.border = element_rect(colour = "#c8c8c8", fill = NA, linewidth = 0.4),
          legend.box.spacing = unit(3, "pt"), legend.key.spacing.y = unit(2, "pt"),
          axis.title.y = element_text(size = 12, face = "bold", lineheight = 0.95, colour = ink),
          plot.title = element_text(size = 14, face = "bold", hjust = 0, margin = margin(0, 0, 6, 0)),
          plot.subtitle = element_text(size = 10.5, colour = ink2, lineheight = 1, margin = margin(0, 0, 6, 0)),
          plot.margin = margin(4, 18, 10, 6))
}
# all variables side by side in one row, in dictionary order; a gap between classes; class name over its first panel
cls = levels(av$class)
pl = list(); wd = c()
for (cl in cls) {
  pns = levels(L$panel)[levels(L$panel) %in% L$panel[L$class == cl]]
  if (length(pl)) { pl = c(pl, list(patchwork::plot_spacer())); wd = c(wd, 0.2) }
  for (i in seq_along(pns)) { pl = c(pl, list(mk_panel(pns[i], if (i == 1) cl else " "))); wd = c(wd, 1) }
}
p_qc = patchwork::wrap_plots(pl, nrow = 1, widths = wd) +
  patchwork::plot_annotation(title = sprintf("Soil QC: all %d sites per variable", sum(has_any)),
                             theme = theme(plot.title = element_text(size = 20)))
qc_w = 2.7 * length(levels(L$panel)) + 0.25 * (length(cls) - 1); qc_h = 10
ggsave(file.path(out_dir, "02_qc_boxplots.pdf"), p_qc, width = qc_w, height = qc_h, limitsize = FALSE)
ggsave(file.path(out_dir, "02_qc_boxplots.png"), p_qc, width = qc_w, height = qc_h, dpi = 150, bg = "white", limitsize = FALSE)

# ---- QC figure 02b: distribution of every soil variable, raw values on linear axes (before QC, original ranges) -----
Dn = do.call(rbind, lapply(allv, function(v) {
  x = V(v)[has_any]; x = x[!is.na(x)]; u = unit_of[[v]]
  data.frame(panel = paste(strwrap(paste0(if (v == "Soil N") "Total N" else sub("^Soil ", "", v),
                                          if (!is.na(u) && nzchar(u)) paste0(" (", u, ")") else ""), 30), collapse = "\n"),
             value = x)
}))
Dn$panel = factor(Dn$panel, unique(Dn$panel))
p = ggplot(Dn, aes(value)) +
  geom_histogram(bins = 40, fill = "#8c8c8c", colour = "white", linewidth = 0.15) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  facet_wrap(~ panel, ncol = 5, scales = "free") +
  labs(x = NULL, y = "Sites") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(size = 9, hjust = 0, face = "bold", lineheight = 0.95), axis.text = element_text(size = 8),
        axis.title = element_text(size = 10), panel.spacing = unit(10, "pt"))
save_fig(p, "02b_distributions", 12, 8.5)

# ---- 2. transform ----------------------------------------------------------------------------------------------
logged = setdiff(names(vars), c("bd", "ph"))
offset = sapply(logged, function(k) if (any(X[[k]] == 0, na.rm = TRUE)) min(X[[k]][X[[k]] > 0], na.rm = TRUE) / 2 else 0)
Xt = X; for (k in logged) Xt[[k]] = log10(X[[k]] + offset[[k]])
skew = function(v) e1071::skewness(v, na.rm = TRUE)
var_table = data.frame(key = names(vars), variable = unname(vars), label = unname(short[names(vars)]),
  transform = ifelse(names(vars) %in% logged, ifelse(offset[names(vars)] > 0, paste0("log10(x + ", signif(offset[names(vars)], 3), ")"), "log10"), "none"),
  n = colSums(!is.na(X)), skew_raw = round(sapply(X, skew), 2), skew_transformed = round(sapply(Xt, skew), 2))
wt(var_table, "variables.tsv")
wt(data.frame(SampleSiteCode = soil$SampleSiteCode, Xt, check.names = FALSE), "soil_qc_transformed.tsv")   # QC applied, transformed; read by er18_soil_plant_variance.R
Z = scale(Xt)
keep = complete.cases(Z) & !is.na(soil$veg) & !is.na(soil$area)
Zc = Z[keep, ]; meta = soil[keep, c("SampleSiteCode", "area", "veg", "date", "ext_N_high_group")]
cat(sprintf("QC: %d flags (%d values set to NA); complete cases for multivariate analyses: %d of %d sites\n",
            nrow(qc), sum(qc$action == "set to NA"), nrow(Zc), nrow(Z)))

# correlation matrix (Spearman, transformed values)
cm = cor(Xt, use = "pairwise.complete.obs", method = "spearman"); dimnames(cm) = list(short[colnames(cm)], short[colnames(cm)])
ord = hclust(as.dist(1 - abs(cm)))$order
cml = as.data.table(as.table(cm[ord, ord])); setnames(cml, c("x", "y", "rho"))
# pairs discussed in CONCLUSIONS.md section 5 and Supplementary Methods, boxed by how they are interpreted
rel = rbind(
  data.frame(type = "Expected from soil processes", a = c("Bulk density", "Bulk density", "Bulk density", "Bulk density",
    "Bulk density", "Bulk density", "Microbial C", "Microbial C", "Microbial N", "Microbial C", "Microbial N",
    "Extractable org. C", "Extractable org. C", "Nitrate", "Nitrate", "Nitrate"),
    b = c("TOC", "Microbial C", "Microbial N", "Extractable org. C", "Total extractable N", "Water content",
    "Microbial N", "Water content", "Water content", "TOC", "TOC", "TOC", "Ammonium", "Ammonium", "pH", "Dissolved org. N")),
  data.frame(type = "Arising from how variables are calculated", a = c("Total extractable N", "Water content", "Water content"),
    b = c("Dissolved org. N", "Total extractable N", "Dissolved org. N")),
  data.frame(type = "Inconsistent with expectations", a = c("Total N", "Total N"), b = c("TOC", "TIC")))
stopifnot(all(c(rel$a, rel$b) %in% rownames(cm)))
relm = rbind(data.frame(x = rel$a, y = rel$b, type = rel$type), data.frame(x = rel$b, y = rel$a, type = rel$type))
relm$type = factor(relm$type, unique(rel$type))
p = ggplot(cml, aes(x, y)) + geom_tile(aes(fill = rho), colour = "white", linewidth = 0.6) +
  geom_tile(data = relm, aes(colour = type), fill = NA, width = 0.9, height = 0.9, linewidth = 1.1) +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.6, colour = ink) +
  scale_fill_gradient2(low = "#257de0", mid = "#efefef", high = "#ec4647", limits = c(-1, 1), name = "Spearman rho") +
  scale_colour_manual(values = c("#0b8a5f", "#7b4fd6", "#191919"), name = NULL) +
  guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 1.1), order = 2), fill = guide_colourbar(order = 1)) +
  labs(x = NULL, y = NULL, title = "Correlations among soil variables (transformed values)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
save_fig(p, "03_correlations", 9, 8)
wt(data.frame(variable = rownames(cm), round(cm, 3), check.names = FALSE), "correlations_spearman.tsv")

# ---- 3. variance analysis --------------------------------------------------------------------------------------
adjr2 = function(f, d) summary(lm(f, d))$adj.r.squared
uni = do.call(rbind, lapply(names(vars), function(k) {
  d = data.frame(y = Z[, k], area = soil$area, veg = soil$veg)[!is.na(Z[, k]) & !is.na(soil$veg), ]
  ra = adjr2(y ~ area, d); rv = adjr2(y ~ veg, d); rb = adjr2(y ~ area + veg, d)
  m = lm(y ~ area + veg, d); dr = drop1(m, test = "F")
  data.frame(key = k, variable = vars[[k]], label = short[[k]], n = nrow(d),
             area_only = rb - rv, veg_only = rb - ra, shared = ra + rv - rb, unexplained = 1 - rb,
             p_area = dr["area", "Pr(>F)"], p_veg = dr["veg", "Pr(>F)"])
}))
wt(cbind(uni[, 1:4], round(uni[, 5:8], 3), signif(uni[, 9:10], 3)), "variance_partition_univariate.tsv")
ul = melt(as.data.table(uni)[, .(label, area_only, veg_only, shared, unexplained)], id.vars = "label")
ul[, value := pmax(value, 0)]                              # negative adjusted fractions are shown as 0, and
ul[variable == "unexplained", value := 1 - ul[variable != "unexplained", sum(value), by = label][match(ul[variable == "unexplained", label], label), V1]]
# ... "unexplained" is drawn as the remainder so each bar sums to 100 % (table keeps the exact fractions)
ul[, variable := factor(variable, levels = rev(c("area_only", "veg_only", "shared", "unexplained")),
                        labels = rev(c("Sampling area only", "Vegetation type only", "Shared", "Unexplained")))]
ul[, label := factor(label, levels = uni$label[order(uni$unexplained, decreasing = TRUE)])]
p = ggplot(ul, aes(value, label, fill = variable)) + geom_col(width = 0.7, colour = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("Sampling area only" = pal3[1], "Vegetation type only" = pal3[2], "Shared" = pal3[3],
                               "Unexplained" = grey_bg), breaks = c("Sampling area only", "Vegetation type only", "Shared", "Unexplained"), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Share of variance (adjusted R2)", y = NULL, title = "Where does each soil variable vary?",
       subtitle = "Between sampling areas, between vegetation types, or among sites within them") +
  theme(panel.grid.major.y = element_blank())
save_fig(p, "04_variance_partition", 8.5, 5.5)

vp = vegan::varpart(Zc, ~ area, ~ veg, data = meta)
frac = vp$part$indfract
wt(data.frame(fraction = c("sampling area only", "vegetation type only", "shared", "unexplained"),
              adj_r2 = round(frac$Adj.R.square, 4)), "variance_partition_multivariate.tsv")
perm = vegan::adonis2(dist(Zc) ~ area + veg, data = meta, by = "margin", permutations = 999)
wt(data.frame(term = rownames(perm), as.data.frame(perm), check.names = FALSE), "permanova.tsv")

# ---- 4. PCA ----------------------------------------------------------------------------------------------------
pca = prcomp(Zc)
ev = pca$sdev^2
null_ev = replicate(500, prcomp(apply(Zc, 2, sample))$sdev^2)
thr = apply(null_ev, 1, quantile, 0.95)
n_keep = which(ev <= thr)[1] - 1
pv = data.frame(component = paste0("PC", seq_along(ev)), eigenvalue = round(ev, 3), percent = round(100 * ev / sum(ev), 2),
                cumulative = round(100 * cumsum(ev) / sum(ev), 2), parallel_95 = round(thr, 3), retained = seq_along(ev) <= n_keep)
wt(pv, "pca_variance.tsv")
load = pca$rotation; rownames(load) = short[rownames(load)]
wt(data.frame(variable = rownames(load), round(load, 4), check.names = FALSE), "pca_loadings.tsv")
scores = data.frame(meta, round(pca$x, 4), check.names = FALSE); wt(scores, "pca_scores.tsv")
cat(sprintf("PCA: %d components retained by parallel analysis; PC1 %.1f %%, PC2 %.1f %%, PC3 %.1f %%\n",
            n_keep, pv$percent[1], pv$percent[2], pv$percent[3]))

pvp = transform(pv[1:min(10, nrow(pv)), ], component = factor(component, levels = component))
p = ggplot(pvp, aes(component, percent)) + geom_col(aes(fill = retained), width = 0.7) +
  geom_point(aes(y = 100 * parallel_95 / sum(ev)), shape = 95, size = 9, colour = ink) +
  geom_text(aes(label = sprintf("%.0f%%", cumulative)), vjust = -0.6, size = 3, colour = ink2) +
  scale_fill_manual(values = c(`TRUE` = pal3[1], `FALSE` = grey_bg), labels = c(`TRUE` = "retained (beats parallel analysis)", `FALSE` = "not retained"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "Variance explained (%)", title = "PCA of soil variables: variance per component",
       subtitle = "Labels: cumulative %. Dash: 95th percentile of the same component in permuted data") +
  theme(panel.grid.major.x = element_blank())
save_fig(p, "05_pca_scree", 7, 4.5)

lab = function(i) sprintf("PC%d (%.0f%%)", i, pv$percent[i])
sc = scores; sc$veg = factor(sc$veg, levels = c("Meadow", "Shrubs", "Trees"))
ld = data.frame(variable = rownames(load), PC1 = load[, 1], PC2 = load[, 2])
k = 0.9 * max(abs(sc$PC1), abs(sc$PC2)) / max(abs(ld$PC1), abs(ld$PC2))
p1 = ggplot(sc, aes(PC1, PC2)) + geom_hline(yintercept = 0, colour = "#dddddd") + geom_vline(xintercept = 0, colour = "#dddddd") +
  geom_point(aes(fill = veg), shape = 21, colour = "white", stroke = 0.5, size = 2.6, alpha = 0.9) +
  scale_fill_manual(values = setNames(pal3, c("Meadow", "Shrubs", "Trees")), name = "Vegetation type") +
  labs(x = lab(1), y = lab(2), title = "Sites") + coord_equal()
p2 = ggplot(ld) + geom_hline(yintercept = 0, colour = "#dddddd") + geom_vline(xintercept = 0, colour = "#dddddd") +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2), colour = ink2, linewidth = 0.5,
               arrow = arrow(length = unit(0.12, "cm"))) +
  ggrepel::geom_text_repel(aes(PC1, PC2, label = variable), size = 3, colour = ink, min.segment.length = 1, seed = 1) +
  labs(x = "PC1 loading", y = "PC2 loading", title = "Variable loadings") + coord_equal()
save_fig(patchwork::wrap_plots(p1, p2, nrow = 1), "06_pca_biplot", 12, 6)

bg = sc[, c("PC1", "PC2")]
p = ggplot(sc, aes(PC1, PC2)) + geom_point(data = bg, colour = grey_bg, size = 1.2) +
  geom_point(fill = pal3[1], shape = 21, colour = "white", stroke = 0.4, size = 2.2) +
  facet_wrap(~ area) + labs(x = lab(1), y = lab(2), title = "PCA scores by sampling area",
                            subtitle = "Each panel highlights one sampling area; grey = all other sites") + coord_equal()
save_fig(p, "07_pca_by_sampling_area", 11, 9)

p = ggplot(sc, aes(PC1, PC2)) + geom_point(data = bg, colour = grey_bg, size = 1.2) +
  geom_point(data = sc[sc$ext_N_high_group, ], fill = pal3[2], shape = 21, colour = "white", stroke = 0.4, size = 2.4) +
  labs(x = lab(1), y = lab(2), title = "Sites in the high total-extractable-N group (orange)") + coord_equal()
save_fig(p, "08_pca_ext_N_high_group", 6.5, 6)

# robust PCA (MCD)
mcd = robustbase::covMcd(Zc, cor = TRUE)
rload = eigen(mcd$cor)$vectors; dimnames(rload) = list(short[colnames(Zc)], paste0("PC", seq_len(ncol(Zc))))
for (j in seq_len(ncol(rload))) if (sum(rload[, j] * pca$rotation[, j]) < 0) rload[, j] = -rload[, j]
tucker = sapply(1:3, function(j) sum(rload[, j] * pca$rotation[, j]) / sqrt(sum(rload[, j]^2) * sum(pca$rotation[, j]^2)))
rd = sqrt(mcd$mah); cut = sqrt(qchisq(0.975, ncol(Zc)))
wt(data.frame(variable = rownames(rload), round(rload[, 1:3], 4), check.names = FALSE), "robust_pca_loadings.tsv")
wt(data.frame(meta[, c("SampleSiteCode", "area", "veg")], robust_distance = round(rd, 3), outlying = rd > cut),
   "robust_distances.tsv")
cat(sprintf("Robust PCA: Tucker congruence with classical PC1-3 = %s; %d of %d sites outlying (robust distance > %.2f)\n",
            paste(round(tucker, 3), collapse = ", "), sum(rd > cut), length(rd), cut))
org = X$toc[keep] > 20
pca_no = prcomp(Zc[!org, ])
cong_no = sapply(1:3, function(j) abs(sum(pca$rotation[, j] * pca_no$rotation[, j])) /
                   sqrt(sum(pca$rotation[, j]^2) * sum(pca_no$rotation[, j]^2)))
oc = rbind(data.frame(quantity = "organic-soil sites (TOC > 20 %) in the complete-case set", value = sum(org)),
           data.frame(quantity = "of these, outlying in the robust (MCD) fit", value = sum(rd[org] > cut)),
           data.frame(quantity = "median robust distance: organic soils / other sites", value = round(median(rd[org]) / median(rd[!org]), 2)),
           data.frame(quantity = paste0("PC", 1:3, " Tucker congruence, classical PCA with vs without organic soils"), value = round(cong_no, 3)),
           data.frame(quantity = paste0("PC", 1:3, " Tucker congruence, classical vs robust PCA"), value = round(tucker, 3)),
           data.frame(quantity = paste0("PC", 1:3, " % variance without organic soils"), value = round(100 * pca_no$sdev[1:3]^2 / sum(pca_no$sdev^2), 2)))
plane = function(a, b) svd(t(qr.Q(qr(a))) %*% qr.Q(qr(b)))$d
oc = rbind(oc, data.frame(quantity = c("PC2-3 plane, classical vs robust: canonical cosines", "PC1-3 space, classical vs robust: canonical cosines",
                                       "share outlying in MCD: high extractable-N group", "share outlying in MCD: other sites"),
                          value = c(paste(round(plane(pca$rotation[, 2:3], rload[, 2:3]), 3), collapse = ", "),
                                    paste(round(plane(pca$rotation[, 1:3], rload[, 1:3]), 3), collapse = ", "),
                                    round(mean(rd[meta$ext_N_high_group] > cut), 2), round(mean(rd[!meta$ext_N_high_group] > cut), 2))))
wt(oc, "organic_soils_check.tsv")
wt(data.frame(SampleSiteCode = meta$SampleSiteCode[org], TOC = X$toc[keep][org], robust_distance = round(rd[org], 2),
              outlying = rd[org] > cut, PC1 = round(pca$x[org, 1], 2), PC2 = round(pca$x[org, 2], 2)), "organic_soils_sites.tsv")
cat(sprintf("Organic soils: %d sites, %d outlying in MCD; PC1-3 congruence without them = %s\n", sum(org), sum(rd[org] > cut),
            paste(round(cong_no, 3), collapse = ", ")))
cl = rbind(data.frame(variable = rownames(load), component = rep(c("PC1", "PC2"), each = nrow(load)),
                      loading = unname(c(load[, 1], load[, 2])), method = "Classical", row.names = NULL),
           data.frame(variable = rownames(rload), component = rep(c("PC1", "PC2"), each = nrow(rload)),
                      loading = unname(c(rload[, 1], rload[, 2])), method = "Robust (MCD)", row.names = NULL))
cl$variable = factor(cl$variable, levels = rownames(load)[order(load[, 1])])
p = ggplot(cl, aes(loading, variable, fill = method)) + geom_vline(xintercept = 0, colour = "#dddddd") +
  geom_point(shape = 21, colour = "white", stroke = 0.4, size = 2.8, position = position_dodge(width = 0.5)) +
  scale_fill_manual(values = c(Classical = pal3[1], `Robust (MCD)` = pal3[2]), name = NULL) +
  facet_wrap(~ component) + labs(x = "Loading", y = NULL, title = "Are the components driven by outliers?",
  subtitle = sprintf("Classical vs robust PCA loadings; Tucker congruence PC1 %.2f, PC2 %.2f", tucker[1], tucker[2]))
save_fig(p, "09_pca_robust_vs_classical", 9, 5.5)

# t-SNE
ts = Rtsne::Rtsne(Zc, perplexity = 30, pca = FALSE, check_duplicates = FALSE)$Y
tsd = data.frame(meta, tSNE1 = round(ts[, 1], 4), tSNE2 = round(ts[, 2], 4)); wt(tsd, "tsne.tsv")
tsd$veg = factor(tsd$veg, levels = c("Meadow", "Shrubs", "Trees"))
p = ggplot(tsd, aes(tSNE1, tSNE2)) +
  geom_point(aes(fill = veg), shape = 21, colour = "white", stroke = 0.5, size = 2.4, alpha = 0.9) +
  scale_fill_manual(values = setNames(pal3, c("Meadow", "Shrubs", "Trees")), name = "Vegetation type") +
  labs(title = "t-SNE of soil variables (perplexity 30)", subtitle = "Distances between clusters are not meaningful in t-SNE") +
  coord_equal() + theme(axis.text = element_blank())
save_fig(p, "10_tsne", 7, 6.5)

# ---- 5. is the high extractable-N group a lab batch? -----------------------------------------------------------
g = soil$ext_N_high_group; ok = !is.na(g)
tst = list()
ft = fisher.test(table(soil$date[ok], g[ok]), simulate.p.value = TRUE, B = 1e5)
tst[[1]] = data.frame(test = "association with collection date (Fisher, simulated)", statistic = NA, p = ft$p.value)
ft = fisher.test(table(soil$area[ok], g[ok]), simulate.p.value = TRUE, B = 1e5)
tst[[2]] = data.frame(test = "association with sampling area (Fisher, simulated)", statistic = NA, p = ft$p.value)
# runs of consecutive site numbers: observed number of runs vs permutations
num = as.integer(substr(soil$SampleSiteCode, 1, 3)); gs = g[order(num)]; gs = gs[!is.na(gs)]
nruns = function(v) sum(v[-1] != v[-length(v)]) + 1
perm_runs = replicate(10000, nruns(sample(gs)))
tst[[3]] = data.frame(test = "fewer runs along site number than by chance (permutation)", statistic = nruns(gs),
                      p = mean(perm_runs <= nruns(gs)))
d = data.frame(y = Xt$tn_ext, Xt[, c("doc", "no3", "nh4", "mbn", "toc", "n")], g = g)
d = d[complete.cases(d), ]
fit = lm(y ~ doc + no3 + nh4 + mbn + toc + n, data = d[!d$g, ])
res_hi = d$y[d$g] - predict(fit, d[d$g, ]); sdr = sigma(fit)
tst[[4]] = data.frame(test = "high group: median residual of log10 total extractable N under the normal-group model (in model SDs)",
                      statistic = round(median(res_hi) / sdr, 2), p = NA)
tst[[5]] = data.frame(test = "share of the normal-group model R2 (how well the other variables predict total extractable N)",
                      statistic = round(summary(fit)$r.squared, 3), p = NA)
pg = vegan::adonis2(dist(Zc) ~ area + veg + ext_N_high_group, data = meta, by = "margin", permutations = 999)
Zn = Zc[, setdiff(colnames(Zc), c("tn_ext", "don"))]
pg2 = vegan::adonis2(dist(Zn) ~ area + veg + ext_N_high_group, data = meta, by = "margin", permutations = 999)
tst[[6]] = data.frame(test = "PERMANOVA, high group after area and vegetation (all 13 variables): R2", statistic = round(pg["ext_N_high_group", "R2"], 4), p = pg["ext_N_high_group", "Pr(>F)"])
tst[[7]] = data.frame(test = "PERMANOVA, high group after area and vegetation (without the 2 extractable-N variables): R2", statistic = round(pg2["ext_N_high_group", "R2"], 4), p = pg2["ext_N_high_group", "Pr(>F)"])
wt(do.call(rbind, tst), "ext_N_high_group_tests.tsv")
wx = do.call(rbind, lapply(names(vars), function(k) { a = X[[k]][g %in% TRUE]; b = X[[k]][g %in% FALSE]
  data.frame(variable = vars[[k]], median_high = signif(median(a, na.rm = TRUE), 3), median_normal = signif(median(b, na.rm = TRUE), 3),
             ratio = round(median(a, na.rm = TRUE) / median(b, na.rm = TRUE), 2), p_wilcoxon = signif(wilcox.test(a, b)$p.value, 3)) }))
wt(wx, "ext_N_high_group_by_variable.tsv")
cat(sprintf("High extractable-N group: %d sites; residual vs normal-group model = %.1f SD; PERMANOVA R2 without the N variables = %.3f (p = %.3f)\n",
            sum(g, na.rm = TRUE), median(res_hi) / sdr, pg2["ext_N_high_group", "R2"], pg2["ext_N_high_group", "Pr(>F)"]))

dd = data.frame(predicted = predict(fit, d), observed = d$y, group = ifelse(d$g, "High group", "Normal group"))
p = ggplot(dd, aes(10^predicted, 10^observed)) + geom_abline(colour = "#dddddd") +
  geom_point(aes(fill = group), shape = 21, colour = "white", stroke = 0.4, size = 2.3, alpha = 0.9) +
  scale_fill_manual(values = c(`Normal group` = pal3[1], `High group` = pal3[2]), name = NULL) +
  scale_x_log10() + scale_y_log10() + coord_equal() +
  labs(x = "Predicted from extractable C, nitrate, ammonium, microbial N, TOC, N (ug/g)", y = "Observed total extractable N (ug/g)",
       title = "Do the other soil variables explain the high extractable-N group?",
       subtitle = "Model fitted on the normal group only; points far above the line are not explained")
save_fig(p, "11_ext_N_high_group_prediction", 7.5, 7)

# ---- 6. sensitivity: impute sites missing <= 2 variables ------------------------------------------------------
impute_pca = function(M, k, iter = 500, tol = 1e-8) {          # iterative PCA (SVD) imputation of standardised data
  miss = is.na(M); Y = M; Y[miss] = 0
  for (it in seq_len(iter)) { sv = svd(Y); fitk = sv$u[, 1:k, drop = FALSE] %*% (sv$d[1:k] * t(sv$v[, 1:k, drop = FALSE]))
    old = Y[miss]; Y[miss] = fitk[miss]; if (sum((Y[miss] - old)^2) < tol * sum(Y^2)) break }
  Y }
nmiss = rowSums(is.na(Z)); use = nmiss <= 2 & !is.na(soil$veg) & !is.na(soil$area) & nmiss < ncol(Z)
Zi = impute_pca(Z[use, ], max(n_keep, 1)); meta_i = soil[use, c("SampleSiteCode", "area", "veg")]
pca_i = prcomp(Zi); ev_i = pca_i$sdev^2
tuck = function(a, b) abs(sum(a * b)) / sqrt(sum(a^2) * sum(b^2))
vp_i = vegan::varpart(Zi, ~ area, ~ veg, data = meta_i)$part$indfract$Adj.R.square
perm_i = vegan::adonis2(dist(Zi) ~ area + veg, data = meta_i, by = "margin", permutations = 999)
sens = rbind(
  data.frame(quantity = paste0("PC", 1:3, " % variance"), complete_cases = round(100 * ev[1:3] / sum(ev), 2),
             imputed = round(100 * ev_i[1:3] / sum(ev_i), 2)),
  data.frame(quantity = paste0("PC", 1:3, " loadings, Tucker congruence with complete-case PCA"), complete_cases = 1,
             imputed = round(sapply(1:3, function(j) tuck(pca$rotation[, j], pca_i$rotation[, j])), 3)),
  data.frame(quantity = paste("varpart adj R2:", c("sampling area only", "vegetation type only", "shared", "unexplained")),
             complete_cases = round(frac$Adj.R.square, 4), imputed = round(vp_i, 4)),
  data.frame(quantity = paste("PERMANOVA R2 (margin):", c("area", "veg")), complete_cases = round(perm[c("area", "veg"), "R2"], 4),
             imputed = round(perm_i[c("area", "veg"), "R2"], 4)),
  data.frame(quantity = "sites", complete_cases = nrow(Zc), imputed = nrow(Zi)),
  data.frame(quantity = "values imputed", complete_cases = 0, imputed = sum(is.na(Z[use, ]))))
wt(sens, "sensitivity_imputation.tsv")
cat(sprintf("Sensitivity: %d sites with imputation (%d values) vs %d complete; PC1 congruence %.3f\n",
            nrow(Zi), sum(is.na(Z[use, ])), nrow(Zc), sens$imputed[4]))

# ---- provenance ------------------------------------------------------------------------------------------------
meta_out = list(inputs = lapply(inputs, function(f) list(file = f, md5 = unname(tools::md5sum(file.path(repo, f))))),
  variables = unname(vars), complete_cases = nrow(Zc), sites = nrow(Z), qc_flags = nrow(qc),
  values_set_na = sum(qc$action == "set to NA"), pcs_retained = n_keep,
  notes = c("TIC kept under its own name; at many acid sites it is unlikely to be carbonate (see qc_flags.tsv)",
            "loss on ignition left out: separate subsample and pretreatment; TOC > 0.75 x LOI at 110 sites",
            "DNA yield left out (lab yield; 10 sites near zero)",
            "total extractable N and dissolved organic N kept; their high group is tested in ext_N_high_group_tests.tsv"),
  r_version = R.version.string, built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
write_json(meta_out, file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Wrote", length(list.files(out_dir)), "files to results/soil_variance_pca/\n")
