### ER 2018 NEON: how much of the soil properties do the measured leaf traits and the plant functional type explain?
### Which soil properties are explained best, and by what? Redo of scripts/er18_pft_soil_variance.R (deleted
### 2026-12-22; in git at 3cb00d1; what it did beyond this script: plant_to_soil/NOTES_soil_covariance_archive.md).
### Spatial information is not used (for now).
###
### Input:  results/soil_variance_pca/soil_qc_transformed.tsv (13 soil variables after QC, log10 except bulk density and pH)
###         results/plant_grouping/plant_functional_groups.tsv (plant sampled at each site and its fine PFT)
###         data/ER18/ER_2018_NEON_leaf-traits.csv (leaf traits of that plant)
### Output: results/plant_grouping/plant_to_soil/
###
### Plant predictors:
###   Leaf traits (6): leaf C, leaf N, leaf C:N, d13C, leaf mass per area, leaf water content (standardized, additive)
###   Leaf traits (7): the 6 plus leaf d15N
###   Fine PFT + tree sp. (13): the 11 fine PFTs with the tree groups split into their species (spruce, fir, pine, aspen)
### Each set is fitted on the sites where its predictors are present: the base sites (fine PFT + tree sp. and the 6 leaf
###   traits present) for leaf traits (6) and fine PFT + tree sp.; the base sites that also have d15N for leaf traits (7).
###   d15N is missing at almost all spruce, fir and pine sites, so leaf traits (7) is fitted on nearly no conifer sites.
###   Leaf traits (6) is also fitted on those d15N sites, so that the effect of adding d15N is read on the same sites.
###
### Step 1: variance explained. For each soil variable and predictor set: linear model, adjusted R2, F test (BH q over all
###   tests), and 10-fold cross-validated R2 (20 repeats; a test site whose group is absent from the training folds is
###   predicted without the group term). All 13 soil variables together (standardized): redundancy analysis on the
###   sites with all 13, adjusted R2, permutation test (999).
### Step 2: decomposition for the best-explained soil variables (cross-validated R2 >= 5 % for at least one set):
###   2a. per plant group: the groups' R2 split exactly into one share per group, n_k (mean_k - mean)^2 / total SS;
###   2b. per leaf trait: Shapley (LMG) shares of the leaf-trait model R2 (exact over all subsets of traits);
###   2c. groups versus leaf traits: variance partitioning (vegan::varpart, adjusted R2): groups only, shared, leaf only.
### Step 3: leaf traits beyond the groups, for every soil variable and all 13 together (as in figure 06b of
###   the former scripts/er18_pft_soil_variance.R, with the 13 groups in place of the 7 PFTs and without the coordinate filter):
###   the leaf traits' (6) adjusted R2 split into the part shared with the 13 groups and the part beyond them
###   (vegan::varpart on all base sites; all 13 together on the sites with all 13, standardized).
### Step 4: the leaf traits and the soil as two sets: which leaf traits go with which soil variables (as in
###   the former scripts/er18_pft_soil_variance.R, without space). Sites with all 13 soil variables; leaf traits (6) on those
###   sites, and leaf traits (7) on those that also have d15N. Standardized variables.
###   Mantel: Pearson and Spearman correlation of the site-by-site Euclidean distances (999 permutations).
###   Co-inertia (ade4): RV with permutation test (999), standardized RV (FactoMineR::coeffRV), share of co-inertia per
###     axis, correlation of the paired axis-1 site scores; drivers = each variable's correlation with its own set's
###     co-inertia axis 1 (axis oriented so that leaf N is positive), 95 % bootstrap intervals (500 resamples of sites).
###   Checks: regularized CCA (ridge shrinkage of each set's correlation matrix toward the identity, chosen by 10-fold
###     cross-validation of the held-out canonical correlation; permutation test re-tunes each time, 999) and sparse CCA
###     (penalized matrix decomposition, Witten et al. 2009; penalties by permutation; bootstrap selection frequency).

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite); library(vegan) })
args = commandArgs(trailingOnly = FALSE); script = sub("^--file=", "", grep("^--file=", args, value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inputs = c(soil = "results/soil_variance_pca/soil_qc_transformed.tsv", pft = "results/plant_grouping/plant_functional_groups.tsv",
           leaf = "data/ER18/ER_2018_NEON_leaf-traits.csv")
out_dir = file.path(repo, "results/plant_grouping/plant_to_soil"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
wt = function(d, f) fwrite(d, file.path(out_dir, f), sep = "\t", na = "NA")
ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2)))
save_fig = function(p, name, w, h) { ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }

# ---- data ---------------------------------------------------------------------------------------------------------
soil_lab = c(bd = "Bulk density", vwc = "Water content", mbc = "Microbial C", mbn = "Microbial N",
             doc = "Extractable org. C", tn_ext = "Total extractable N", no3 = "Nitrate", nh4 = "Ammonium",
             don = "Dissolved org. N", ph = "pH", toc = "TOC", tic = "TIC", n = "Total N")
lf = c(leaf_C = "Leaf_C_weight_percent", leaf_N = "Leaf_N_weight_percent", leaf_CN = "CN", d13C = "d13C",
       LMA = "Leaf_LMA_gm2", LWC = "Leaf_LWC_per", d15N = "d15N")
leaf6 = setdiff(names(lf), "d15N"); leaf7 = names(lf)
tree_short = c("Picea engelmannii" = "Spruce", "Abies lasiocarpa" = "Fir", "Pinus contorta" = "Pine", "Populus tremuloides" = "Aspen")

soil = fread(file.path(repo, inputs["soil"]), data.table = FALSE)
pf = fread(file.path(repo, inputs["pft"]), data.table = FALSE)
leaf = fread(file.path(repo, inputs["leaf"]), data.table = FALSE)
for (k in names(lf)) pf[[k]] = as.numeric(leaf[[lf[[k]]]][match(pf$SampleSiteCode, leaf$SampleSiteCode)])
pf$pft_tree = ifelse(pf$level1 %in% "Tree", unname(tree_short[pf$species]), pf$pft_fine)   # fine PFT + tree species
d = merge(soil, pf, by = "SampleSiteCode")
d = d[complete.cases(d[, c("pft_tree", leaf6)]), ]
d$pft_tree = factor(d$pft_tree)
for (k in names(lf)) d[[k]] = as.numeric(scale(d[[k]]))
ng = nlevels(d$pft_tree)
sets = list("Leaf traits (6)" = leaf6, "Fine PFT + tree sp." = "pft_tree", "Leaf traits (6), d15N sites" = leaf6, "Leaf traits (7)" = leaf7)
site_of = list("Leaf traits (6)" = rep(TRUE, nrow(d)), "Fine PFT + tree sp." = rep(TRUE, nrow(d)),
               "Leaf traits (6), d15N sites" = !is.na(d$d15N), "Leaf traits (7)" = !is.na(d$d15N))
conif = d$pft_tree %in% c("Spruce", "Fir", "Pine")
cat(sprintf("base sites: %d (fine PFT + tree sp., %d groups; 6 leaf traits; %d conifer); with d15N: %d (%d conifer)\n",
            nrow(d), ng, sum(conif), sum(site_of[[3]]), sum(conif & site_of[[3]])))

# ---- step 1: variance explained -----------------------------------------------------------------------------------
cv_r2 = function(dd, terms, k = 10, reps = 20) {
  f = reformulate(terms, "y"); n = nrow(dd); grp = intersect(terms, "pft_tree"); num = setdiff(terms, grp)
  mean(replicate(reps, { fold = sample(rep_len(1:k, n)); pred = numeric(n)
    for (i in 1:k) { tr = dd[fold != i, ]; te = dd[fold == i, ]
      if (length(grp)) tr$pft_tree = droplevels(tr$pft_tree)
      ok = if (length(grp)) te$pft_tree %in% levels(tr$pft_tree) else rep(TRUE, nrow(te)); p = numeric(nrow(te))
      if (any(ok)) { t2 = te[ok, ]; if (length(grp)) t2$pft_tree = factor(as.character(t2$pft_tree), levels(tr$pft_tree))
                     p[ok] = predict(lm(f, tr), t2) }
      if (any(!ok)) p[!ok] = if (length(num)) predict(lm(reformulate(num, "y"), tr), te[!ok, ]) else mean(tr$y)
      pred[fold == i] = p }
    1 - sum((dd$y - pred)^2) / sum((dd$y - mean(dd$y))^2) }))
}
res = do.call(rbind, lapply(names(sets), function(s) { ds = d[site_of[[s]], ]
  dm = ds[complete.cases(ds[, names(soil_lab)]), ]; Y = scale(dm[, names(soil_lab)])
  r = rda(Y ~ ., data = dm[, sets[[s]], drop = FALSE]); a = anova.cca(r, permutations = 999)
  rbind(data.frame(variable = "all", label = "All (RDA)", predictor_set = s, n = nrow(dm), df = a$Df[1],
                   adj_r2 = RsquareAdj(r)$adj.r.squared, p = a$`Pr(>F)`[1], cv_r2 = NA),
        do.call(rbind, lapply(names(soil_lab), function(v) {
          dd = ds[!is.na(ds[[v]]), ]; dd$y = dd[[v]]; sm = summary(lm(reformulate(sets[[s]], "y"), dd)); fs = sm$fstatistic
          data.frame(variable = v, label = soil_lab[[v]], predictor_set = s, n = nrow(dd), df = unname(fs[2]),
                     adj_r2 = sm$adj.r.squared, p = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)), cv_r2 = cv_r2(dd, sets[[s]])) })))
}))
res$q = p.adjust(res$p, "BH")
wt(cbind(res[, 1:5], adj_r2 = round(res$adj_r2, 4), p = signif(res$p, 3), q = signif(res$q, 3), cv_r2 = round(res$cv_r2, 4)),
   "01_variance_explained.tsv")

# figure 01: adjusted R2 per soil variable and predictor set (numbers in %), drawn in the style of the left matrix of
# leaf_traits/01_leaf_traits_by_resolution (same tiles, fill scale, text, labels and cell proportions). Top row: all 13 soil
# variables together (RDA). The soil variables are grouped by type (as in the soil variograms); within a group, ordered by the best value
# over the three sets. Each cell: adjusted R2, and below it in brackets the cross-validated R2 (10-fold, 20 repeats). Dotted vertical line: the columns to its right are fitted on the sites with d15N (almost no
# conifers). Significance (q) and cross-validated R2 are in 01_variance_explained.tsv.
col_lab = c("Leaf traits (6)" = "Leaf traits (6)", "Fine PFT + tree sp." = sprintf("Fine PFT + tree sp. (%d)", ng),
            "Leaf traits (6), d15N sites" = "Leaf traits (6), d15N sites", "Leaf traits (7)" = "Leaf traits (7), d15N sites")
x = res; x$col = factor(col_lab[x$predictor_set], col_lab)
best = with(x[x$variable != "all" & x$predictor_set != "Leaf traits (6), d15N sites", ], tapply(adj_r2, label, max))
soil_class = c(bd = "Physical", vwc = "Physical", mbc = "Microbial", mbn = "Microbial", doc = "Extractable C and N",
               tn_ext = "Extractable C and N", no3 = "Extractable C and N", nh4 = "Extractable C and N",
               don = "Extractable C and N", ph = "Acidity", toc = "Organic matter,\nC and N", tic = "Organic matter,\nC and N",
               n = "Organic matter,\nC and N")
x$class = factor(ifelse(x$variable == "all", " ", soil_class[x$variable]), c(" ", unique(soil_class)))   # RDA row: no group label
rows = c("All (RDA)", names(sort(best, decreasing = TRUE)))      # within each group: best explained first
x$row = factor(x$label, rev(rows))
pct = function(v) ifelse(abs(v) < 0.005, "0", sprintf("%.0f", 100 * v))
x$txt = ifelse(is.na(x$cv_r2), pct(x$adj_r2), sprintf("%s\n(%s)", pct(x$adj_r2), pct(x$cv_r2)))   # cross-validated R2 in brackets
# vertical bar between each group title and its variable labels (x in tile columns, left of the labels)
bar_x = 0.5 - 1.69
bars = do.call(rbind, lapply(setdiff(levels(x$class), " "), function(k)
  data.frame(class = factor(k, levels(x$class)), y0 = 0.6, y1 = length(unique(x$row[x$class == k])) + 0.4)))
p1 = ggplot(x, aes(col, row)) + geom_tile(aes(fill = pmax(adj_r2, 0)), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), colour = ink, size = 3.4, lineheight = 0.85) +
  scale_fill_gradient(low = "#f5f5f5", high = "#8a8a8a", labels = scales::percent, name = "Adjusted R2\n(cross-validated\nR2)",
                      limits = c(0, max(x$adj_r2)), guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(6, "lines"))) +
  geom_vline(xintercept = 2.5, colour = ink, linewidth = 0.3, linetype = "22") +
  geom_segment(data = bars, aes(x = bar_x, xend = bar_x, y = y0, yend = y1), inherit.aes = FALSE, colour = ink, linewidth = 0.6) +
  facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
  coord_cartesian(xlim = c(0.5, length(col_lab) + 0.5), expand = FALSE, clip = "off") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(colour = ink, size = 12, face = "bold", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(colour = ink, size = 12, face = "bold"),
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, colour = ink, size = 12, face = "bold", margin = margin(0, 9, 0, 0)),
        panel.spacing.y = unit(14, "pt"),
        panel.grid = element_blank(), legend.position = "right", legend.box.spacing = unit(4, "pt"), legend.justification = "center",
        legend.title = element_text(size = 11, face = "bold"), legend.text = element_text(size = 10), plot.margin = margin(2, 2, 2, 2))
save_fig(p1, "01_variance_explained", 8.6, 8.2)

# ---- step 2: decomposition for the best-explained soil variables --------------------------------------------------
# Best explained: cross-validated R2 >= 5 % for at least one predictor set in step 1.
cvmax = tapply(res$cv_r2[res$variable != "all"], res$variable[res$variable != "all"], max)
top = names(soil_lab)[names(soil_lab) %in% names(cvmax)[cvmax >= 0.05]]
cat("best-explained soil variables:", paste(soil_lab[top], collapse = ", "), "\n")
leaf_lab = c(leaf_C = "Leaf C", leaf_N = "Leaf N", leaf_CN = "Leaf C:N", d13C = "Leaf d13C", LMA = "Leaf mass per area",
             LWC = "Leaf water content", d15N = "Leaf d15N")
grp_kind = c(Spruce = "Trees", Fir = "Trees", Pine = "Trees", Aspen = "Trees", "EcM shrub" = "Shrubs", "Deciduous AM shrub" = "Shrubs",
             "Evergreen AM shrub" = "Shrubs", "ErM shrub" = "Shrubs", "AM forb" = "Forbs", "N-fixing forb" = "Forbs",
             "Non-/facultatively mycorrhizal forb" = "Forbs", "AM graminoid" = "Graminoids", "NM graminoid" = "Graminoids")
stopifnot(setequal(names(grp_kind), levels(d$pft_tree)))

# 2a. per plant group: the variance explained by the 13 groups is the spread of the group means around the overall mean;
# it splits exactly into one share per group, n_k (mean_k - mean)^2 / total sum of squares (shares add up to the R2).
# Signed by the direction of the group mean (+ above the overall mean, - below).
g_share = do.call(rbind, lapply(top, function(v) { ok = !is.na(d[[v]]); y = d[[v]][ok]; g = droplevels(d$pft_tree[ok])
  m = tapply(y, g, mean); n = tapply(y, g, length); sst = sum((y - mean(y))^2)
  data.frame(variable = v, label = soil_lab[[v]], group = names(m), n = as.integer(n), group_mean = unname(m), overall_mean = mean(y),
             share = unname(n * (m - mean(y))^2 / sst), direction = ifelse(m > mean(y), "above", "below"), r2 = sum(n * (m - mean(y))^2) / sst) }))
wt(transform(g_share, group_mean = signif(group_mean, 4), overall_mean = signif(overall_mean, 4), share = round(share, 4), r2 = round(r2, 4)),
   "02_share_by_plant_group.tsv")

# 2b. per leaf trait: Shapley (LMG) decomposition of the R2 of the leaf-trait model, each trait's gain in R2 averaged over
# all orders of entry (exact, all subsets). Shares add up to the model R2. Sign: direction of the trait's simple correlation.
shapley = function(y, X) { p = ncol(X); key = function(S) if (length(S)) paste(sort(S), collapse = ",") else "none"
  subs = unlist(lapply(0:p, function(k) combn(p, k, simplify = FALSE)), recursive = FALSE)
  subs[[1]] = integer(0)
  R = setNames(sapply(subs, function(S) if (!length(S)) 0 else summary(lm(y ~ X[, S, drop = FALSE]))$r.squared), sapply(subs, key))
  sapply(seq_len(p), function(j) sum(sapply(subs[!sapply(subs, function(S) j %in% S)], function(S) { k = length(S)
    factorial(k) * factorial(p - k - 1) / factorial(p) * (R[[key(c(S, j))]] - R[[key(S)]]) }))) }
l_share = do.call(rbind, lapply(top, function(v) do.call(rbind, lapply(c("Leaf traits (6)", "Leaf traits (7)"), function(s) {
  ok = site_of[[s]] & !is.na(d[[v]]); y = d[[v]][ok]; X = as.matrix(d[ok, sets[[s]]])
  data.frame(variable = v, label = soil_lab[[v]], predictor_set = s, n = sum(ok), trait = sets[[s]], share = shapley(y, X),
             r = as.numeric(cor(X, y)), r2 = summary(lm(y ~ X))$r.squared) }))))
wt(transform(l_share, share = round(share, 4), r = round(r, 3), r2 = round(r2, 4)), "02_share_by_leaf_trait.tsv")

# 2c. leaf traits versus the 13 groups (variance partitioning, adjusted R2; vegan::varpart): groups only, shared, leaf
# traits only. Leaf traits (6) on all sites; leaf traits (7) on the d15N sites.
part = do.call(rbind, lapply(top, function(v) do.call(rbind, lapply(c("Leaf traits (6)", "Leaf traits (7)"), function(s) {
  ok = site_of[[s]] & !is.na(d[[v]]); dd = d[ok, ]; dd$pft_tree = droplevels(dd$pft_tree)
  f = varpart(dd[[v]], ~ pft_tree, as.data.frame(dd[, sets[[s]]]), data = dd)$part$indfract$Adj.R.square
  data.frame(variable = v, label = soil_lab[[v]], leaf_set = s, n = nrow(dd), groups_only = f[1], leaf_only = f[2], shared = f[3]) }))))
part$total = part$groups_only + part$leaf_only + part$shared
wt(cbind(part[, 1:4], round(part[, 5:8], 4)), "02_partition_groups_vs_leaf.tsv")

# ---- step 3: leaf traits (6) beyond the 13 groups, every soil variable and all 13 together ------------------------
beyond = do.call(rbind, lapply(c("all", names(soil_lab)), function(v) {
  if (v == "all") { dd = d[complete.cases(d[, names(soil_lab)]), ]; y = scale(dd[, names(soil_lab)]) } else { dd = d[!is.na(d[[v]]), ]; y = dd[[v]] }
  dd$pft_tree = droplevels(dd$pft_tree)
  vp = varpart(y, ~ pft_tree, as.data.frame(dd[, leaf6]), data = dd)
  data.frame(variable = v, label = if (v == "all") "All (RDA)" else soil_lab[[v]], n = nrow(dd),
             groups_total = vp$part$fract$Adj.R.square[1], leaf_total = vp$part$fract$Adj.R.square[2],
             groups_only = vp$part$indfract$Adj.R.square[1], leaf_only = vp$part$indfract$Adj.R.square[2], shared = vp$part$indfract$Adj.R.square[3]) }))
wt(cbind(beyond[, 1:3], round(beyond[, 4:8], 4)), "03_leaf_beyond_groups.tsv")

# ---- figures 02-05 ------------------------------------------------------------------------------------------------
# Shared style with figure 01: tiles, bold 12 pt labels, group titles with a bar on the left, wider gaps between groups.
col_soil = setNames(soil_lab[top], top)
heat_theme = theme(axis.text.x = element_text(colour = ink, size = 12, face = "bold", angle = 45, hjust = 1, vjust = 1),
  axis.text.y = element_text(colour = ink, size = 12, face = "bold"), strip.placement = "outside",
  strip.text.y.left = element_text(angle = 0, hjust = 1, colour = ink, size = 12, face = "bold", margin = margin(0, 9, 0, 0)),
  strip.text.x = element_text(colour = ink, size = 12, face = "bold"), panel.spacing.y = unit(14, "pt"), panel.spacing.x = unit(14, "pt"),
  panel.grid = element_blank(), legend.position = "right", legend.box.spacing = unit(4, "pt"),
  legend.title = element_text(size = 11, face = "bold"), legend.text = element_text(size = 10), plot.margin = margin(2, 2, 2, 2))
div_fill = function(name, lim) scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#d6604d", midpoint = 0, limits = c(-lim, lim),
  labels = function(b) paste0(round(100 * abs(b)), "%"), name = name, guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(7, "lines")))
seq_fill = function(name, lim) scale_fill_gradient(low = "#f4f7fb", high = "#6b9ee3", limits = c(0, lim), labels = scales::percent,
  name = name, guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(6, "lines")))   # as in figure 01
group_bars = function(z, cls, bx) do.call(rbind, lapply(levels(z[[cls]]), function(k)
  data.frame(cl = factor(k, levels(z[[cls]])), y0 = 0.6, y1 = length(unique(z$row[z[[cls]] == k])) + 0.4))) |>
  (\(b) { names(b)[1] = cls; b$bx = bx; b })()
sgn = function(s, up) ifelse(100 * s < 0.5, "0", sprintf("%s%.0f", ifelse(up, "+", "-"), 100 * s))

# theme of figures 02 and 03: vertical column labels; column groups below the labels (line above each), row groups on
# the left (bar after each title)
share_theme = theme(strip.placement = "outside",
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 11),
        axis.text.y = element_text(size = 11),
        strip.text.x.bottom = element_text(colour = ink, size = 12, face = "bold", margin = margin(5, 0, 0, 0)),
        strip.text.y.left = element_text(angle = 0, hjust = 1, colour = ink, size = 12, face = "bold", margin = margin(0, 9, 0, 0)),
        strip.background.x = ggh4x::element_part_rect(side = "t", colour = ink, linewidth = 0.6, fill = NA), strip.clip = "off",
        plot.margin = margin(5, 22, 5, 5),
        strip.background.y = ggh4x::element_part_rect(side = "r", colour = ink, linewidth = 0.6, fill = NA),
        strip.switch.pad.grid = unit(4, "pt"))

# figure 02: share of each soil variable's variance from each plant group, in %: n_k (mean_k - mean)^2 / total SS. Orange
# and +: the group's mean is above the overall mean; purple and -: below (legend: colour bar with a double-headed arrow). The shares in a row add up to the (unadjusted) R2 of
# the 13 groups. Rows: soil variables grouped by type as in figure 01 (bar after each group title); columns: the plant
# groups, with their growth form below the labels (line above each growth form).
z = g_share
nn = tapply(z$n, z$group, max)
z$col = sprintf("%s (%d)", sub("Non-/facultatively mycorrhizal", "Non-/fac. myc.", z$group), nn[z$group])
z$kind = factor(grp_kind[z$group], c("Trees", "Shrubs", "Forbs", "Graminoids"))
z$col = factor(z$col, unique(z$col[order(z$kind, -nn[z$group])]))
z$val = ifelse(z$direction == "above", z$share, -z$share); z$txt = sgn(z$share, z$direction == "above")
z$class = factor(soil_class[z$variable], intersect(unique(soil_class), soil_class[top]))
col_above = "#d6604d"; col_below = "#2166ac"      # red: group mean above the overall mean (or positive correlation); blue: below
lim2 = max(z$share)
ord = names(sort(tapply(z$r2, z$variable, max), decreasing = TRUE))          # within a soil group: best explained first
z$row = factor(soil_lab[z$variable], rev(soil_lab[ord]))
p2 = ggplot(z, aes(col, row)) +
  geom_tile(aes(fill = val), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), colour = ink, size = 3) +
  scale_fill_gradient2(low = col_below, mid = "#f7f7f7", high = col_above, midpoint = 0, limits = c(-1, 1) * lim2, guide = "none") +
  facet_grid(class ~ kind, scales = "free", space = "free", switch = "both") +
  coord_cartesian(expand = FALSE) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + heat_theme +
  share_theme
# legend: colour bar of the share, with a double-headed arrow beside it (top: positive side, bottom: negative side) and a
# dash at the zero level; shared by figures 02 and 03
arrow_legend = function(lim, title, lab_top, lab_bottom) {
  lv = data.frame(y = seq(-lim, lim, length.out = 101)); br = pretty(c(0, lim), 3); br = br[br <= lim]; br = sort(unique(c(-br, br)))
  ggplot(lv) + geom_tile(aes(0, y, fill = y), width = 0.5, height = diff(lv$y)[1] * 1.02) +
    scale_fill_gradient2(low = col_below, mid = "#f7f7f7", high = col_above, midpoint = 0, limits = c(-1, 1) * lim, guide = "none") +
    annotate("segment", x = 0.27, xend = 0.36, y = br, yend = br, colour = ink, linewidth = 0.3) +
    annotate("text", x = 0.42, y = br, label = ifelse(br == 0, "0", paste0(round(100 * abs(br)), "%")), hjust = 0, size = 3.4, colour = ink) +
    annotate("segment", x = 1.25, xend = 1.25, y = -lim, yend = lim, colour = ink, linewidth = 0.5,
             arrow = arrow(ends = "both", length = unit(5, "pt"), type = "open")) +
    annotate("segment", x = 1.13, xend = 1.37, y = 0, yend = 0, colour = ink, linewidth = 0.5) +
    annotate("text", x = 1.42, y = lim * 0.85, label = lab_top, hjust = 0, vjust = 1, size = 3.4, colour = ink, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = 1.42, y = -lim * 0.85, label = lab_bottom, hjust = 0, vjust = 0, size = 3.4, colour = ink, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = -0.25, y = lim * 1.12, label = title, hjust = 0, vjust = 0, size = 12 / .pt, fontface = "bold", colour = ink) +
    coord_cartesian(xlim = c(-0.3, 3.2), ylim = c(-lim * 1.05, lim * 1.3), expand = FALSE, clip = "off") + theme_void()
}
with_legend = function(p, l, lw = 0.32) patchwork::wrap_plots(p, patchwork::wrap_plots(patchwork::plot_spacer(), l, patchwork::plot_spacer(),
                                                                            heights = c(0.35, 1.9, 0.25)), widths = c(1, lw))
p2 = with_legend(p2, arrow_legend(lim2, "Share of variance", "Group mean\nabove the\noverall mean", "Group mean\nbelow the\noverall mean"))
save_fig(p2, "02_share_by_plant_group", 10.4, 5.6)

# figure 03: Shapley share of each leaf trait in each soil variable's variance, in %, in the style of figure 02. Orange and
# +: the trait correlates positively with the soil variable; purple and -: negatively. Rows: soil variables grouped by
# type; columns: the 6 traits (6-trait model, all sites), then leaf d15N as the last column, taken from the 7-trait model
# on the d15N sites (not marked on the figure: the figure legend must say so; it is not additive with the other six).
z = l_share
z = z[z$predictor_set == "Leaf traits (6)" | z$trait == "d15N", ]
z$col = factor(leaf_lab[z$trait], leaf_lab)
z$val = ifelse(z$r > 0, z$share, -z$share); z$txt = sgn(z$share, z$r > 0)
z$class = factor(soil_class[z$variable], intersect(unique(soil_class), soil_class[top]))
z$row = factor(soil_lab[z$variable], rev(soil_lab[ord]))
lim3 = max(z$share)
p3 = ggplot(z, aes(col, row)) +
  geom_tile(aes(fill = val), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), colour = ink, size = 3) +
  scale_fill_gradient2(low = col_below, mid = "#f7f7f7", high = col_above, midpoint = 0, limits = c(-1, 1) * lim3, guide = "none") +
  facet_grid(class ~ ., scales = "free", space = "free", switch = "y") +
  coord_cartesian(expand = FALSE) +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + heat_theme + share_theme
p3 = with_legend(p3, arrow_legend(lim3, "Share of variance", "Positive\ncorrelation", "Negative\ncorrelation"), lw = 0.45)
save_fig(p3, "03_share_by_leaf_trait", 8.6, 5)

# figure 04: soil variance explained by the leaf traits (6), split into the part shared with the 13 groups and the part
# beyond them (adjusted R2; bar length = leaf-trait total; negative fractions drawn as 0). Rows grouped by soil type as
# in figures 01-03 (bar after each group title; within a group, best explained first); all 13 together on top.
cls = c(" ", unique(soil_class))
z = rbind(data.frame(beyond[, c("variable", "label")], part = "Shared with the 13 groups", value = pmax(beyond$shared, 0)),
          data.frame(beyond[, c("variable", "label")], part = "Leaf traits beyond the groups", value = pmax(beyond$leaf_only, 0)))
z$part = factor(z$part, c("Shared with the 13 groups", "Leaf traits beyond the groups"))
bt = beyond; bt$x = pmax(bt$leaf_total, pmax(bt$shared, 0) + pmax(bt$leaf_only, 0))
lev = rev(bt$label[order(match(ifelse(bt$variable == "all", " ", soil_class[bt$variable]), cls), -bt$leaf_total)])
for (k in c("z", "bt")) { x = get(k); x$class = factor(ifelse(x$variable == "all", " ", soil_class[x$variable]), cls); x$label = factor(x$label, lev); assign(k, x) }
# group bars drawn as segments left of the variable labels (in x units; clip off), none for the RDA row
gb4 = do.call(rbind, lapply(cls[-1], function(k) data.frame(class = factor(k, cls), y1 = sum(bt$class == k) + 0.4)))
bx4 = -0.0765
p5 = ggplot(z, aes(value, label)) +
  geom_col(aes(fill = part), width = 0.72, colour = "white", linewidth = 0.4, position = position_stack(reverse = TRUE)) +
  geom_text(data = bt, aes(x = x, label = sprintf("%.0f", 100 * pmax(leaf_total, 0))), hjust = -0.3, size = 3.4, colour = ink) +
  scale_fill_manual(values = c("Shared with the 13 groups" = "#d4d4d4", "Leaf traits beyond the groups" = "#a3a3a3"), name = NULL) +
  scale_x_continuous(labels = function(b) paste0(100 * b, "%"), expand = expansion(mult = c(0, 0.08))) +
  geom_segment(data = gb4, aes(x = bx4, xend = bx4, y = 0.6, yend = y1), inherit.aes = FALSE, colour = ink, linewidth = 0.6) +
  facet_grid(class ~ ., scales = "free_y", space = "free_y", switch = "y") +
  coord_cartesian(xlim = c(0, max(bt$x) * 1.08), expand = FALSE, clip = "off") +    # bars sit outside the x range
  labs(x = "Soil variance explained by the 6 leaf traits (adjusted R2)", y = NULL) +
  theme(axis.text.y = element_text(colour = ink, size = 12, face = "bold"), axis.text.x = element_text(colour = ink, size = 11, face = "bold"),
        axis.title.x = element_text(colour = ink, size = 12, face = "bold"), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, colour = ink, size = 12, face = "bold", margin = margin(0, 9, 0, 0)),
        strip.switch.pad.grid = unit(16, "pt"), panel.spacing.y = unit(14, "pt"),
        legend.position = "top", legend.text = element_text(size = 11, face = "bold"),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
save_fig(p5, "04_leaf_beyond_groups", 8.6, 7.4)

# figure 05: partition of each soil variable between the 13 groups and the leaf traits (adjusted R2, stacked).
z = do.call(rbind, lapply(c("groups_only", "shared", "leaf_only"), function(k) data.frame(part[, c("variable", "label", "leaf_set")], fraction = k, value = part[[k]])))
z$fraction = factor(z$fraction, c("groups_only", "shared", "leaf_only"), c("Groups only", "Shared", "Leaf traits only"))
z$col = factor(col_soil[z$variable], rev(col_soil))
z$panel = factor(ifelse(z$leaf_set == "Leaf traits (6)", "13 groups vs 6 leaf traits\n(all sites)", "13 groups vs 7 leaf traits\n(d15N sites)"),
                 c("13 groups vs 6 leaf traits\n(all sites)", "13 groups vs 7 leaf traits\n(d15N sites)"))
z$txt = ifelse(z$value >= 0.02, sprintf("%.0f", 100 * z$value), "")
p4 = ggplot(z, aes(pmax(value, 0), col, fill = fraction)) + geom_col(width = 0.7, colour = "white", linewidth = 0.4,
                                                                    position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = txt, colour = fraction == "Groups only", group = fraction), position = position_stack(vjust = 0.5, reverse = TRUE), size = 3.6) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = ink), guide = "none") +      # white text on the dark grey
  scale_fill_manual(values = c("Groups only" = "#5f5f5f", "Shared" = "#d4d4d4", "Leaf traits only" = "#a3a3a3"), name = NULL) +
  scale_x_continuous(labels = function(b) paste0(100 * b, "%"), expand = expansion(mult = c(0, 0.04))) +
  facet_grid(~ panel) + labs(x = "Variance explained (adjusted R2)", y = NULL) +
  theme(axis.text = element_text(colour = ink, size = 12, face = "bold"), axis.title.x = element_text(colour = ink, size = 12, face = "bold"),
        strip.text = element_text(colour = ink, size = 12, face = "bold"), legend.position = "top",
        legend.text = element_text(size = 11, face = "bold"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing.x = unit(14, "pt"))
save_fig(p4, "05_partition_groups_vs_leaf", 10, 4.6)

# ---- step 4: the leaf traits and the soil as two sets -------------------------------------------------------------
suppressPackageStartupMessages({ library(ade4); library(patchwork) })
set.seed(2)
nb = 500; nperm = 999
ih = function(C) { e = eigen(C, symmetric = TRUE); e$vectors %*% diag(1 / sqrt(pmax(e$values, 1e-10))) %*% t(e$vectors) }
rcca_fit = function(X, Y, lx, ly) {
  Cxx = (1 - lx) * cor(X) + lx * diag(ncol(X)); Cyy = (1 - ly) * cor(Y) + ly * diag(ncol(Y))
  Kx = ih(Cxx); Ky = ih(Cyy); s = svd(Kx %*% cor(X, Y) %*% Ky, nu = 1, nv = 1)
  list(a = drop(Kx %*% s$u), b = drop(Ky %*% s$v)) }
lam = c(0, 0.2, 0.5, 0.8)
rcca_tune = function(X, Y, folds) {
  grid = expand.grid(lx = lam, ly = lam)
  grid$cv = apply(grid, 1, function(g) mean(sapply(split(seq_len(nrow(X)), folds), function(te) {
    f = rcca_fit(X[-te, ], Y[-te, ], g[1], g[2]); cor(X[te, ] %*% f$a, Y[te, ] %*% f$b)[1] })))
  grid[which.max(grid$cv), ] }
rcca_run = function(X, Y) {
  folds = sample(rep(1:10, length.out = nrow(X)))
  best = rcca_tune(X, Y, folds); f = rcca_fit(X, Y, best$lx, best$ly)
  nul = replicate(nperm, rcca_tune(X, Y[sample(nrow(Y)), ], folds)$cv)
  list(lx = best$lx, ly = best$ly, r_in = cor(X %*% f$a, Y %*% f$b)[1], r_cv = best$cv, p = (sum(nul >= best$cv) + 1) / (nperm + 1),
       sx = cor(X, X %*% f$a)[, 1], sy = cor(Y, Y %*% f$b)[, 1]) }
soft = function(x, dd) sign(x) * pmax(abs(x) - dd, 0)
l2n = function(x) { n = sqrt(sum(x^2)); if (n == 0) x else x / n }
bsearch = function(a, s) { if (sum(abs(l2n(a))) <= s) return(0); lo = 0; hi = max(abs(a))
  for (i in 1:60) { m = (lo + hi) / 2; if (sum(abs(l2n(soft(a, m)))) < s) hi = m else lo = m }; (lo + hi) / 2 }
scca_fit = function(X, Y, cx, cy) {
  C = crossprod(X, Y); v = svd(C, nu = 0, nv = 1)$v[, 1]; sx = max(1, cx * sqrt(ncol(X))); sy = max(1, cy * sqrt(ncol(Y)))
  for (i in 1:50) { a = drop(C %*% v); u = l2n(soft(a, bsearch(a, sx))); b = drop(crossprod(C, u)); v = l2n(soft(b, bsearch(b, sy))) }
  list(u = setNames(u, colnames(X)), v = setNames(v, colnames(Y)), r = cor(X %*% u, Y %*% v)[1]) }
scca_run = function(X, Y) {
  pen = c(0.3, 0.5, 0.7); grid = expand.grid(cx = pen, cy = pen)
  grid$z = apply(grid, 1, function(g) { r0 = scca_fit(X, Y, g[1], g[2])$r
    rp = replicate(25, scca_fit(X[sample(nrow(X)), ], Y, g[1], g[2])$r); (r0 - mean(rp)) / sd(rp) })
  g = grid[which.max(grid$z), ]; f = scca_fit(X, Y, g$cx, g$cy)
  bs = replicate(nb, { i = sample(nrow(X), replace = TRUE); b = scca_fit(X[i, ], Y[i, ], g$cx, g$cy); c(b$u != 0, b$v != 0) })
  list(r = f$r, u = f$u, v = f$v, freq = rowMeans(bs)) }
two_sets = function(traits, keep) {
  dd = d[complete.cases(d[, names(soil_lab)]) & keep, ]
  L = scale(dd[, traits]); S = scale(dd[, names(soil_lab)])
  m1 = mantel(dist(L), dist(S), method = "pearson", permutations = nperm); m2 = mantel(dist(L), dist(S), method = "spearman", permutations = nperm)
  dx = dudi.pca(as.data.frame(L), scannf = FALSE, nf = ncol(L)); dy = dudi.pca(as.data.frame(S), scannf = FALSE, nf = ncol(S))
  ci = coinertia(dx, dy, scannf = FALSE, nf = 2); rt = randtest(ci, nrepet = nperm); rvs = FactoMineR::coeffRV(L, S)$rvstd
  sgn = sign(cor(L[, "leaf_N"], ci$lX[, 1]))
  stx = sgn * cor(L, ci$lX[, 1])[, 1]; sty = sgn * cor(S, ci$lY[, 1])[, 1]
  bs = replicate(nb, { i = sample(nrow(L), replace = TRUE)
    b = coinertia(dudi.pca(as.data.frame(L[i, ]), scannf = FALSE, nf = ncol(L)), dudi.pca(as.data.frame(S[i, ]), scannf = FALSE, nf = ncol(S)), scannf = FALSE, nf = 1)
    v = c(cor(L[i, ], b$lX[, 1])[, 1], cor(S[i, ], b$lY[, 1])[, 1]); if (cor(v, c(stx, sty)) < 0) -v else v })
  ci95 = t(apply(bs, 1, quantile, c(0.025, 0.975)))
  rc = rcca_run(L, S); sc = scca_run(L, S); rs = sign(cor(rc$sx, stx)); ss = sign(cor(sc$u, stx))
  drv = data.frame(set = rep(c("Leaf traits", "Soil"), c(ncol(L), ncol(S))), variable = c(colnames(L), colnames(S)),
                   label = c(leaf_lab[colnames(L)], soil_lab[colnames(S)]),
                   coinertia_r = c(stx, sty), lo = ci95[, 1], hi = ci95[, 2], axis2_r = c(cor(L, ci$lX[, 2])[, 1], cor(S, ci$lY[, 2])[, 1]),
                   rcca_r = rs * c(rc$sx, rc$sy), scca_weight = ss * c(sc$u, sc$v), scca_freq = sc$freq)
  share = ci$eig / sum(ci$eig)
  sm = data.frame(
    analysis = c("Mantel", "Mantel", rep("Co-inertia", 5), rep("Regularized CCA", 4), rep("Sparse CCA", 3)),
    statistic = c("Pearson r of distances", "Spearman r of distances", "RV", "Standardized RV", "Share of co-inertia, axis 1",
                  "Share of co-inertia, axis 2", "Correlation of paired axis-1 scores", "First canonical r, in-sample",
                  "First canonical r, cross-validated", "Shrinkage leaf", "Shrinkage soil", "First canonical r", "Leaf traits kept", "Soil variables kept"),
    value = c(m1$statistic, m2$statistic, ci$RV, rvs, share[1], share[2], cor(ci$lX[, 1], ci$lY[, 1]), rc$r_in, rc$r_cv, rc$lx, rc$ly,
              sc$r, sum(sc$u != 0), sum(sc$v != 0)),
    p = c(m1$signif, m2$signif, rt$pvalue, NA, NA, NA, NA, NA, rc$p, NA, NA, NA, NA, NA))
  list(n = nrow(dd), drv = drv, sm = sm, share = share) }
cat("two sets: leaf traits (6) ...\n"); ts6 = two_sets(leaf6, TRUE)
cat("two sets: leaf traits (7), d15N sites ...\n"); ts7 = two_sets(leaf7, !is.na(d$d15N))
tsl = list("Leaf traits (6), all sites" = ts6, "Leaf traits (7), d15N sites" = ts7)
wt(do.call(rbind, lapply(names(tsl), function(k) data.frame(leaf_set = k, n = tsl[[k]]$n, tsl[[k]]$sm[, 1:2], value = round(tsl[[k]]$sm$value, 4), p = tsl[[k]]$sm$p))),
   "04_covariation_summary.tsv")
wt(do.call(rbind, lapply(names(tsl), function(k) { x = tsl[[k]]$drv; data.frame(leaf_set = k, x[, 1:3], round(x[, 4:10], 3)) })),
   "04_covariation_drivers.tsv")

# figure 06: co-inertia of the leaf traits and the soil: each variable's correlation with its own set's co-inertia axes
# 1 and 2 (the paired axes are what the two sets share). Left: 6 leaf traits, all sites; right: 7 leaf traits, d15N sites.
set_col = c("Leaf traits" = "#009E73", "Soil" = "#D55E00")
circ = data.frame(x = cos(seq(0, 2 * pi, length.out = 200)), y = sin(seq(0, 2 * pi, length.out = 200)))
circle_plot = function(ts, title) {
  sm = ts$sm; rv = sm$value[sm$statistic == "RV"]; prv = sm$p[sm$statistic == "RV"]
  ggplot(ts$drv) +
    geom_path(data = circ, aes(x, y), colour = "#c8c8c8", linewidth = 0.4) +
    geom_hline(yintercept = 0, colour = "#c8c8c8", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#c8c8c8", linewidth = 0.3) +
    geom_segment(aes(0, 0, xend = coinertia_r, yend = axis2_r, colour = set), linewidth = 0.9, arrow = arrow(length = unit(6, "pt"), type = "open")) +
    ggrepel::geom_label_repel(aes(coinertia_r, axis2_r, label = label, colour = set), size = 3.5, fontface = "bold", seed = 1, box.padding = 0.4,
                              label.size = NA, fill = alpha("white", 0.85), label.padding = unit(1.5, "pt"), max.overlaps = Inf,
                              min.segment.length = 0.2, segment.colour = "#9e9e9e", show.legend = FALSE) +
    scale_colour_manual(values = set_col, name = NULL) + coord_equal(xlim = c(-1.05, 1.05), ylim = c(-1.05, 1.05)) +
    labs(x = sprintf("Co-inertia axis 1 (%.0f%% of co-inertia)", 100 * ts$share[1]), y = sprintf("Co-inertia axis 2 (%.0f%%)", 100 * ts$share[2]),
         title = sprintf("%s (%d sites)\nRV = %.2f, p = %.3f", title, ts$n, rv, prv)) +
    theme(axis.text = element_text(colour = ink, face = "bold", size = 10), axis.title = element_text(colour = ink, face = "bold", size = 12),
          legend.position = "top", legend.text = element_text(face = "bold", size = 11), plot.title = element_text(colour = ink, face = "bold", size = 12))
}
p6 = patchwork::wrap_plots(circle_plot(ts6, "6 leaf traits, all sites"),
                           circle_plot(ts7, "7 leaf traits, d15N sites") + theme(legend.position = "none"))
save_fig(p6, "06_coinertia", 14, 7.6)

# figure 07: drivers of the covariation: each variable's correlation with its own set's co-inertia axis 1, with 95 %
# bootstrap intervals (leaf N positive). Left: 6 leaf traits, all sites; right: 7 leaf traits, d15N sites.
z = do.call(rbind, lapply(names(tsl), function(k) data.frame(panel = k, tsl[[k]]$drv)))
z$panel = factor(z$panel, names(tsl)); z$set = factor(z$set, c("Leaf traits", "Soil"))
ord7 = z[z$panel == names(tsl)[1], ]; ord7 = ord7[order(ord7$coinertia_r), ]
z$label = factor(z$label, unique(c(ord7$label, leaf_lab[["d15N"]])))
p7 = ggplot(z, aes(coinertia_r, label, colour = set)) +
  geom_vline(xintercept = 0, colour = "#9e9e9e", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.7) + geom_point(size = 2.6) +
  scale_colour_manual(values = set_col, name = NULL) +
  facet_grid(set ~ panel, scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(-1, 1)) +
  labs(x = "Correlation with co-inertia axis 1 (95% bootstrap interval)", y = NULL) +
  theme(axis.text = element_text(colour = ink, size = 11, face = "bold"), axis.title.x = element_text(colour = ink, size = 12, face = "bold"),
        strip.text = element_text(colour = ink, size = 12, face = "bold"), legend.position = "none",
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), panel.spacing = unit(12, "pt"))
save_fig(p7, "07_covariation_drivers", 10, 7)

# ---- provenance ------------------------------------------------------------------------------------------------
md5 = function(f) unname(tools::md5sum(file.path(repo, f)))
write_json(list(script = "scripts/er18_plant_to_soil.R", run = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                inputs = lapply(inputs, function(f) list(path = f, md5 = md5(f))), sites = nrow(d), sites_d15N = sum(site_of[[3]]),
                groups = ng, R = R.version.string, vegan = as.character(packageVersion("vegan"))),
           file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat("done\n")
