### ER 2018 NEON: plant functional groups (PFTs) of the sampled plants, and how well they work
### Input:  data/ER18/ER_2018_NEON_vegetation.csv (growth form, taxonomy and vegetation type of the plant sampled at each site)
###         data/ER18/ER_2018_NEON_plant-traits.tsv (make_er18_plant_traits.R: leaf habit, mycorrhizal type, N fixation
###           from FungalRoot and USDA PLANTS)
###         data/ER18/ER_2018_NEON_leaf-traits.csv (leaf properties measured on the sampled plant)
### Output: results/plant_functional_groups/ (tables .tsv, figures .pdf and .png, run.source.json)
###
### 1. Groups, built only from the documented traits by a fixed rule (pft_rules.tsv):
###    level 1  growth form: tree, shrub (subshrubs included), forb, graminoid
###    fine     growth form x leaf habit (woody plants only: evergreen or not; a woody plant without a leaf-habit value
###             is treated as not evergreen) x mycorrhizal type x N fixation (forbs only):
###               Tree: evergreen EcM | deciduous EcM
###               Shrub: EcM | ErM | AM deciduous | AM evergreen
###               Forb: N-fixing | AM | non- or facultatively mycorrhizal (NM, AM/NM)
###               Graminoid: AM | NM
###    PFT      the fine groups with at least min_sites (15) sites are kept. A smaller group is merged, within its growth
###             form, into the group with the same mycorrhizal type if there is one, else into the largest group; if
###             every group of a growth form is small, they become one group for that growth form.
###    Sites whose sampled cover is not a plant (bare soil, litter, unidentified "other forb") get no group.
### 2. Do the groups separate the measured leaf traits? For each leaf trait (leaf C, N, C:N, d13C, leaf mass per area,
###    leaf water content) and for all six together (redundancy analysis), the variance explained
###    (adjusted R2) and its 10-fold cross-validated value (20 repeats), for each plant resolution: vegetation type,
###    growth form, PFT, fine PFT, family, genus, species. Plus a PCA of the leaf traits coloured by PFT.
###    Leaf d15N is not one of the six: it records the site's N cycle (N source, nitrification, mycorrhizal fractionation)
###    more than a property of the plant, and it is missing at 101 sites. It is tested on its own, on the sites that have
###    it, and shown as a separate row below the six in figure 01 (not in the PCA or figure 03).
###    The coarsest grouping that explains about as much as the finer ones is the useful resolution.
### All resolutions are compared on the same sites (all plant information present). Soil and microbial variables are
###   deliberately not used here: the groups are defined and checked on plant information only.
### Figures: 01 leaf traits by resolution (heatmap), 02 leaf-trait PCA by PFT, 03 cross-validated R2 by resolution.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite) })
args = commandArgs(trailingOnly = FALSE); script = sub("^--file=", "", grep("^--file=", args, value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inputs = c(vegetation = "data/ER18/ER_2018_NEON_vegetation.csv", plant_traits = "data/ER18/ER_2018_NEON_plant-traits.tsv",
           leaf = "data/ER18/ER_2018_NEON_leaf-traits.csv")
out_dir = file.path(repo, "results/plant_functional_groups"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
min_sites = 15
set.seed(1)
wt = function(d, f) fwrite(d, file.path(out_dir, f), sep = "\t", na = "NA")
ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
          plot.title = element_text(face = "bold", size = 13), plot.title.position = "plot", legend.position = "top"))
save_fig = function(p, name, w, h) { ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }

# ---- data -----------------------------------------------------------------------------------------------------
veg = fread(file.path(repo, inputs["vegetation"]), data.table = FALSE)
ptr = fread(file.path(repo, inputs["plant_traits"]), data.table = FALSE)
leaf = fread(file.path(repo, inputs["leaf"]), data.table = FALSE)
m = match(veg$plant_id, ptr$plant_id)
pl = data.frame(SampleSiteCode = veg$SampleSiteCode, plant_id = veg$plant_id, vegetation = veg$vegetation_type,
                species = veg$taxon, genus = sub(" .*", "", veg$taxon),
                family = ifelse(is.na(veg$usda_family) | veg$usda_family == "", veg$ncbi_family, veg$usda_family),
                growth_form = veg$growth_form, leaf_habit = ptr$leaf_habit[m], mycorrhiza = ptr$mycorrhizal_type[m],
                n_fixing = ptr$n_fixing[m])
pl[pl == ""] = NA

# ---- 1. groups -------------------------------------------------------------------------------------------------
gf = c("Tree" = "Tree", "Shrub" = "Shrub", "Subshrub" = "Shrub", "Forb/herb" = "Forb", "Graminoid" = "Graminoid")
pl$level1 = unname(gf[pl$growth_form])
woody = pl$level1 %in% c("Tree", "Shrub")
ever = !is.na(pl$leaf_habit) & pl$leaf_habit == "evergreen"
myc = pl$mycorrhiza
pl$pft_fine = with(pl, ifelse(is.na(level1) | is.na(myc), NA,
  ifelse(level1 == "Tree", paste(ifelse(ever, "Evergreen", "Deciduous"), myc, "tree"),
  ifelse(level1 == "Shrub", ifelse(myc == "AM", paste(ifelse(ever, "Evergreen", "Deciduous"), "AM shrub"), paste(myc, "shrub")),
  ifelse(level1 == "Forb", ifelse(!is.na(n_fixing) & n_fixing == "yes", "N-fixing forb", ifelse(myc == "AM", "AM forb", "Non-/facultatively mycorrhizal forb")),
  paste(myc, "graminoid"))))))
fine_myc = function(g) sub(".*\\b(AM|EcM|ErM|NM)\\b.*", "\\1", ifelse(grepl("Non-/fac", g), "NM", ifelse(grepl("N-fixing", g), "AM", g)))
cnt = table(pl$pft_fine)
fine = unique(pl[!is.na(pl$pft_fine), c("level1", "pft_fine")]); fine$sites = as.integer(cnt[fine$pft_fine])
fine$myc = fine_myc(fine$pft_fine); fine$pft = fine$pft_fine; fine$rule = "kept (>= min_sites)"
for (g1 in unique(fine$level1)) {
  i = which(fine$level1 == g1); big = i[fine$sites[i] >= min_sites]
  if (!length(big)) { fine$pft[i] = paste0(g1, "s"); fine$rule[i] = sprintf("all %s groups < %d sites: merged into one %s group", tolower(g1), min_sites, tolower(g1)); next }
  for (j in setdiff(i, big)) {
    same = big[fine$myc[big] == fine$myc[j]]
    tgt = if (length(same)) same[which.max(fine$sites[same])] else big[which.max(fine$sites[big])]
    fine$pft[j] = fine$pft_fine[tgt]
    fine$rule[j] = sprintf("%d sites < %d: merged into %s (%s)", fine$sites[j], min_sites, fine$pft_fine[tgt],
                           if (length(same)) "same mycorrhizal type" else "largest group of its growth form")
  }
}
pl$pft = fine$pft[match(pl$pft_fine, fine$pft_fine)]
lab = c("Evergreen EcM tree" = "Evergreen conifers", "Deciduous EcM tree" = "Deciduous EcM trees", "EcM shrub" = "EcM shrubs",
        "Deciduous AM shrub" = "AM shrubs", "N-fixing forb" = "N-fixing forbs", "AM forb" = "AM forbs", "Graminoids" = "Graminoids")
stopifnot(all(unique(na.omit(pl$pft)) %in% names(lab)))
pl$pft = unname(lab[pl$pft]); fine$pft = unname(lab[fine$pft])
pft_levels = c("Evergreen conifers", "Deciduous EcM trees", "EcM shrubs", "AM shrubs", "N-fixing forbs", "AM forbs", "Graminoids")
fine = fine[order(match(fine$pft, pft_levels), -fine$sites), ]
fine$taxa = sapply(fine$pft_fine, function(g) { t = sort(table(pl$species[pl$pft_fine %in% g]), decreasing = TRUE)
  paste(sprintf("%s (%d)", names(t), t), collapse = "; ") })
wt(fine[, c("level1", "pft_fine", "myc", "sites", "pft", "rule", "taxa")], "pft_rules.tsv")
wt(pl[, c("SampleSiteCode", "plant_id", "species", "genus", "family", "vegetation", "growth_form", "leaf_habit", "mycorrhiza",
          "n_fixing", "level1", "pft_fine", "pft")], "plant_functional_groups.tsv")
tx = unique(pl[!is.na(pl$pft), c("species", "family", "growth_form", "leaf_habit", "mycorrhiza", "n_fixing", "pft_fine", "pft")])
tx$sites = as.integer(table(pl$species)[tx$species]); tx = tx[order(match(tx$pft, pft_levels), -tx$sites), ]
wt(tx, "pft_taxa.tsv")
cat(sprintf("PFT assigned at %d of %d sites\n", sum(!is.na(pl$pft)), nrow(pl))); print(table(pl$pft)[pft_levels])

# ---- shared: variance explained by each resolution ------------------------------------------------------------
res_terms = c("Vegetation type" = "vegetation", "Growth form" = "level1", "PFT" = "pft", "Fine PFT" = "pft_fine",
              "Family" = "family", "Genus" = "genus", "Species" = "species")
lf = c(leaf_C = "Leaf_C_weight_percent", leaf_N = "Leaf_N_weight_percent", leaf_CN = "CN", d13C = "d13C",
       LMA = "Leaf_LMA_gm2", LWC = "Leaf_LWC_per")
lf_lab = c(leaf_C = "Leaf C", leaf_N = "Leaf N", leaf_CN = "Leaf C:N", d13C = "Leaf d13C",
           LMA = "Leaf mass per area", LWC = "Leaf water content")
for (k in names(lf)) pl[[k]] = as.numeric(leaf[[lf[[k]]]][match(pl$SampleSiteCode, leaf$SampleSiteCode)])
pl$d15N = as.numeric(leaf$d15N[match(pl$SampleSiteCode, leaf$SampleSiteCode)])
extra_lab = c(d15N = "Leaf d15N (not in the 6)")
d = pl[complete.cases(pl[, res_terms]), ]
for (k in res_terms) d[[k]] = factor(d[[k]])
d$pft = factor(d$pft, pft_levels)
cat(sprintf("sites with every resolution: %d\n", nrow(d)))

cv_r2 = function(y, f, k = 10, reps = 20) {
  n = length(y); mean(replicate(reps, { fold = sample(rep_len(1:k, n)); pred = numeric(n)
    for (i in 1:k) { tr = fold != i; mu = tapply(y[tr], f[tr], mean); p = mu[as.character(f[!tr])]
                     p[is.na(p)] = mean(y[tr]); pred[!tr] = p }
    1 - sum((y - pred)^2) / sum((y - mean(y))^2) }))
}
explain = function(vars, labs, what) do.call(rbind, lapply(names(vars), function(v) do.call(rbind, lapply(names(res_terms), function(r) {
  ok = !is.na(d[[v]]); y = d[[v]][ok]; f = droplevels(d[[res_terms[[r]]]][ok]); sm = summary(lm(y ~ f)); fs = sm$fstatistic
  data.frame(set = what, variable = v, label = labs[[v]], resolution = r, groups = nlevels(f), n = length(y),
             adj_r2 = sm$adj.r.squared, p = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)), cv_r2 = cv_r2(y, f))
}))))
multi = function(cols, label, what) { dm = d[complete.cases(d[, cols]), ]; Y = scale(dm[, cols])
  do.call(rbind, lapply(names(res_terms), function(r) { f = droplevels(dm[[res_terms[[r]]]]); rr = vegan::rda(Y ~ f)
    a = vegan::anova.cca(rr, permutations = 999)
    data.frame(set = what, variable = "all", label = label, resolution = r, groups = nlevels(f), n = nrow(dm),
               adj_r2 = vegan::RsquareAdj(rr)$adj.r.squared, p = a$`Pr(>F)`[1], cv_r2 = NA) })) }

# ---- 2. leaf traits ----------------------------------------------------------------------------------------------
lt = rbind(multi(names(lf), "6 leaf traits (w/o d15N)", "leaf"), explain(lf_lab, lf_lab, "leaf"), explain(extra_lab, extra_lab, "leaf_extra"))
res = lt; res$q = p.adjust(res$p, "BH")
wt(cbind(res[, 1:6], adj_r2 = round(res$adj_r2, 4), p = signif(res$p, 3), q = signif(res$q, 3), cv_r2 = round(res$cv_r2, 4)),
   "variance_explained_by_resolution.tsv")

# ---- figures -------------------------------------------------------------------------------------------------
# figure 01: adjusted R2 per leaf trait and resolution (numbers in %). Top row: the 6 leaf traits together (redundancy
# analysis); bottom row, below the dashed line: leaf d15N, tested alone and not part of the 6. One text colour; the
# fill scale is kept light enough for it. Significance (q) is in the table. Growth form is left out of
# the figure (kept in the table and figure 03). Dotted vertical lines bracket the PFTs. Cross-validated values are in
# variance_explained_by_resolution.tsv and figure 03.
heat = function(x, drop = "Growth form") {
  x = x[!x$resolution %in% drop, ]; keep = setdiff(names(res_terms), drop)
  first = x$label[x$variable == "all"][1]
  core = x$variable != "all" & x$set != "leaf_extra"; sp = x[x$resolution == "Species" & core, ]
  extra = unique(x$label[x$set == "leaf_extra"])
  rows = c(first, sp$label[order(-sp$adj_r2)], extra)
  x$label = factor(x$label, rev(rows)); x$resolution = factor(x$resolution, keep)
  ng = tapply(x$groups, x$resolution, max); x$col = factor(sprintf("%s\n%d groups", x$resolution, ng[as.character(x$resolution)]),
                                                           sprintf("%s\n%d groups", keep, ng[keep]))
  x$txt = ifelse(x$adj_r2 < 0.005, "0", sprintf("%.0f", 100 * x$adj_r2))
  ggplot(x, aes(col, label)) + geom_tile(aes(fill = pmax(adj_r2, 0)), colour = "white", linewidth = 0.8) +
    geom_text(aes(label = txt), colour = ink, size = 3.8) +
    scale_fill_gradient(low = "#f4f7fb", high = "#6b9ee3", labels = scales::percent, name = "Adjusted R2",
                        limits = c(0, max(x$adj_r2)), guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(10, "lines"))) +
    geom_hline(yintercept = length(rows) - 0.5, colour = ink, linewidth = 0.4) +
    geom_hline(yintercept = length(extra) + 0.5, colour = ink, linewidth = 0.4, linetype = "22") +
    geom_vline(xintercept = match("PFT", keep) + c(-0.5, 1.5), colour = ink, linewidth = 0.3, linetype = "22") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(colour = ink, size = 9.5), axis.text.y = element_text(colour = ink), panel.grid = element_blank(),
          legend.position = "right", legend.title = element_text(size = 10))
}
save_fig(heat(res), "01_leaf_traits_by_resolution", 9, 4.8)

pcs = d[complete.cases(d[, names(lf)]), ]
pc = prcomp(pcs[, names(lf)], scale. = TRUE); ve = summary(pc)$importance[2, 1:2]
sc = data.frame(pc$x[, 1:2], pft = pcs$pft)
ld = data.frame(pc$rotation[, 1:2] * 3.2, var = lf_lab[rownames(pc$rotation)])
cen = aggregate(cbind(PC1, PC2) ~ pft, sc, mean)
pft_col = c("Evergreen conifers" = "#1b5e20", "Deciduous EcM trees" = "#66bb6a", "EcM shrubs" = "#257de0", "AM shrubs" = "#7b4fd6",
            "N-fixing forbs" = "#f47230", "AM forbs" = "#e6b400", "Graminoids" = "#8d6e63")
p = ggplot(sc, aes(PC1, PC2)) +
  stat_ellipse(aes(colour = pft), level = 0.68, linewidth = 0.6) +
  geom_point(aes(colour = pft), size = 1.6, alpha = 0.55) +
  geom_segment(data = ld, aes(0, 0, xend = PC1, yend = PC2), colour = ink2, linewidth = 0.4, arrow = arrow(length = unit(5, "pt"))) +
  ggrepel::geom_text_repel(data = ld, aes(PC1 * 1.08, PC2 * 1.08, label = var), colour = ink2, size = 3.2, seed = 1, min.segment.length = Inf) +
  ggrepel::geom_label_repel(data = cen, aes(label = pft, colour = pft), size = 3, fill = "white", alpha = 0.9, seed = 1,
                            box.padding = 0.6, min.segment.length = 0, show.legend = FALSE) +
  scale_colour_manual(values = pft_col, name = NULL) +
  labs(x = sprintf("PC1 (%.0f %%)", 100 * ve[1]), y = sprintf("PC2 (%.0f %%)", 100 * ve[2]),
       title = "Measured leaf traits by plant functional group",
       subtitle = sprintf("PCA of the 6 leaf traits, %d sites; ellipses hold ~68 %% of each group", nrow(sc))) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(alpha = 1, size = 2.5))) + coord_equal()
save_fig(p, "02_leaf_trait_pca_by_pft", 9, 8)

cmp = res[res$variable != "all" & res$set == "leaf" & res$resolution %in% c("Vegetation type", "Growth form", "PFT", "Fine PFT", "Species"), ]
cmp$resolution = factor(cmp$resolution, c("Vegetation type", "Growth form", "PFT", "Fine PFT", "Species"))
z = cmp[cmp$resolution == "PFT", ]; cmp$label = factor(cmp$label, z$label[order(z$cv_r2)])
p = ggplot(cmp, aes(cv_r2, label, colour = resolution)) +
  geom_vline(xintercept = 0, colour = "#c8c8c8") +
  geom_point(size = 2.4, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("Vegetation type" = "#b4b4b4", "Growth form" = "#8d6e63", "PFT" = "#f47230", "Fine PFT" = "#257de0", "Species" = "#191919"), name = NULL) +
  scale_x_continuous(labels = scales::percent) + coord_cartesian(xlim = c(max(min(cmp$cv_r2), -0.15), NA)) +
  labs(x = "Cross-validated R2 (variance explained at sites not used to fit)", y = NULL,
       title = "Coarse or fine? Leaf-trait variance explained at new sites",
       subtitle = "Points below -15 % are drawn at the left edge") +
  theme(panel.grid.major.y = element_line(colour = "#ececec"))
save_fig(p, "03_crossvalidated_by_resolution", 8.5, 5)

# ---- provenance ------------------------------------------------------------------------------------------------
md5 = function(f) unname(tools::md5sum(file.path(repo, f)))
write_json(list(script = "scripts/er18_plant_functional_groups.R", run = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                inputs = lapply(inputs, function(f) list(path = f, md5 = md5(f))), min_sites = min_sites,
                sites_with_pft = sum(!is.na(pl$pft)), sites_compared = nrow(d), R = R.version.string,
                vegan = as.character(packageVersion("vegan"))),
           file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat("done\n")
