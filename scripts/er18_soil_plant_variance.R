### ER 2018 NEON: how much of each soil variable do plants explain?
### Input:  results/soil_variance_pca/soil_qc_transformed.tsv (er18_soil_variance_pca.R: 13 soil variables after QC,
###           log10-transformed except bulk density and pH), one row per site
###         data/ER18/ER_2018_NEON_vegetation.csv (vegetation type and taxonomy of the plant sampled at each site)
###         data/ER18/ER_2018_NEON_plant-traits.tsv (make_er18_plant_traits.R: leaf habit, mycorrhizal type, N fixation)
###         data/ER18/ER_2018_NEON_leaf-traits.csv (measured leaf properties of the plant sampled at each site)
### Output: results/soil_plant_variance/ (tables .tsv, figures .pdf and .png, run.source.json)
###
### Plant categorizations (each site has one sampled plant):
###   vegetation type  Meadow / Shrubs / Trees
###   taxonomy         family (USDA, NCBI where USDA is missing), genus, species (the curated taxon)
###   functional type  growth form, leaf habit, mycorrhizal type, N fixation, and the four together (additive)
###   leaf properties  leaf C, leaf N, leaf C:N, d13C, leaf mass per area, leaf water content (measured on the sampled
###                    plant; continuous, additive linear model). d15N is missing at 101 sites, so it is left out of
###                    the main set and tested separately on the sites that have it.
### Sites: the same sites for every categorization (all plant information present), so the numbers are comparable.
###
### For each soil variable and categorization:
###   adj_r2  adjusted R2 of a linear model (one factor, or the leaf properties), i.e. the share of the soil variable's
###           variance explained by the plant categorization, corrected for the number of groups or predictors
###   p, q    F test p value, and Benjamini-Hochberg q over all tests
###   cv_r2   out-of-sample R2, 10-fold cross-validation repeated 20 times; a site whose group is absent from the
###           training folds is predicted by the training mean. Guards against fitting many small groups (71 species).
### Multivariate: redundancy analysis of all 13 standardized variables (complete cases), adjusted R2 (vegan::RsquareAdj)
###   and permutation test (999).
### Figures: 01 variance explained per soil variable and categorization; 02 adjusted versus cross-validated R2;
###   03 species versus leaf properties partition.
### Partition: species versus leaf properties (vegan::varpart), per variable and multivariate: does measuring the leaf
###   capture what knowing the species explains, and does the leaf add anything beyond species?
### Sampling area is deliberately not included. Plant groups are not randomly placed, so part of what they explain may
###   be location (site conditions that also select the plants); the numbers are associations, not plant effects.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite) })
args = commandArgs(trailingOnly = FALSE); script = sub("^--file=", "", grep("^--file=", args, value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inputs = c(soil = "results/soil_variance_pca/soil_qc_transformed.tsv", vegetation = "data/ER18/ER_2018_NEON_vegetation.csv",
           plant_traits = "data/ER18/ER_2018_NEON_plant-traits.tsv", leaf = "data/ER18/ER_2018_NEON_leaf-traits.csv")
out_dir = file.path(repo, "results/soil_plant_variance"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
wt = function(d, f) fwrite(d, file.path(out_dir, f), sep = "\t", na = "NA")
ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
          plot.title = element_text(face = "bold", size = 13), plot.title.position = "plot", legend.position = "top"))
save_fig = function(p, name, w, h) { ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }

# ---- data -----------------------------------------------------------------------------------------------------
soil = fread(file.path(repo, inputs["soil"]), data.table = FALSE)
veg = fread(file.path(repo, inputs["vegetation"]), data.table = FALSE)
ptr = fread(file.path(repo, inputs["plant_traits"]), data.table = FALSE)
leaf = fread(file.path(repo, inputs["leaf"]), data.table = FALSE)
short = c(bd = "Bulk density", vwc = "Water content", mbc = "Microbial C", mbn = "Microbial N",
          doc = "Extractable org. C", tn_ext = "Total extractable N", no3 = "Nitrate", nh4 = "Ammonium",
          don = "Dissolved org. N", ph = "pH", toc = "TOC", tic = "TIC", n = "Total N")
stopifnot(all(names(short) %in% names(soil)))

pl = data.frame(SampleSiteCode = veg$SampleSiteCode, vegetation = veg$vegetation_type, species = veg$taxon,
                genus = sub(" .*", "", veg$taxon), family = ifelse(is.na(veg$usda_family) | veg$usda_family == "", veg$ncbi_family, veg$usda_family),
                growth_form = veg$growth_form)
m = match(veg$plant_id, ptr$plant_id)
pl$leaf_habit = ptr$leaf_habit[m]; pl$mycorrhiza = ptr$mycorrhizal_type[m]; pl$n_fixing = ptr$n_fixing[m]
lf = c(leaf_C = "Leaf_C_weight_percent", leaf_N = "Leaf_N_weight_percent", leaf_CN = "CN", d13C = "d13C",
       LMA = "Leaf_LMA_gm2", LWC = "Leaf_LWC_per", d15N = "d15N")
for (k in names(lf)) pl[[k]] = as.numeric(leaf[[lf[[k]]]][match(pl$SampleSiteCode, leaf$SampleSiteCode)])
pl[pl == ""] = NA

cat_sets = list(
  "Vegetation type"  = list(group = "Vegetation", terms = "vegetation"),
  "Family"           = list(group = "Taxonomy", terms = "family"),
  "Genus"            = list(group = "Taxonomy", terms = "genus"),
  "Species"          = list(group = "Taxonomy", terms = "species"),
  "Growth form"      = list(group = "Functional type", terms = "growth_form"),
  "Leaf habit"       = list(group = "Functional type", terms = "leaf_habit"),
  "Mycorrhizal type" = list(group = "Functional type", terms = "mycorrhiza"),
  "N fixation"       = list(group = "Functional type", terms = "n_fixing"),
  "All four functional" = list(group = "Functional type", terms = c("growth_form", "leaf_habit", "mycorrhiza", "n_fixing")),
  "Leaf properties"  = list(group = "Leaf", terms = c("leaf_C", "leaf_N", "leaf_CN", "d13C", "LMA", "LWC")))
need = unique(unlist(lapply(cat_sets, `[[`, "terms")))
d = merge(soil, pl, by = "SampleSiteCode")
d = d[complete.cases(d[, need]), ]
for (k in c("vegetation", "family", "genus", "species", "growth_form", "leaf_habit", "mycorrhiza", "n_fixing")) d[[k]] = factor(d[[k]])
for (k in names(lf)) d[[k]] = as.numeric(scale(d[[k]]))
cat(sprintf("sites with all plant information: %d of %d\n", nrow(d), nrow(soil)))
wt(data.frame(categorization = names(cat_sets), group = sapply(cat_sets, `[[`, "group"),
              terms = sapply(cat_sets, function(s) paste(s$terms, collapse = " + ")),
              groups_or_predictors = sapply(cat_sets, function(s) if (length(s$terms) == 1 && is.factor(d[[s$terms]])) nlevels(d[[s$terms]]) else length(s$terms)),
              sites = nrow(d)), "categorizations.tsv")
wt(rbind(data.frame(categorization = "Vegetation type", level = names(table(d$vegetation)), sites = as.integer(table(d$vegetation))),
         data.frame(categorization = "Family", level = names(table(d$family)), sites = as.integer(table(d$family))),
         data.frame(categorization = "Growth form", level = names(table(d$growth_form)), sites = as.integer(table(d$growth_form))),
         data.frame(categorization = "Leaf habit", level = names(table(d$leaf_habit)), sites = as.integer(table(d$leaf_habit))),
         data.frame(categorization = "Mycorrhizal type", level = names(table(d$mycorrhiza)), sites = as.integer(table(d$mycorrhiza))),
         data.frame(categorization = "N fixation", level = names(table(d$n_fixing)), sites = as.integer(table(d$n_fixing)))),
   "category_levels.tsv")

# ---- univariate: adjusted R2, F test, cross-validated R2 -------------------------------------------------------
cv_r2 = function(y, dd, terms, k = 10, reps = 20) {
  f = reformulate(terms, "y"); dd$y = y; n = nrow(dd); out = numeric(reps)
  for (r in seq_len(reps)) {
    fold = sample(rep_len(1:k, n)); pred = numeric(n)
    for (i in 1:k) {
      tr = dd[fold != i, ]; te = dd[fold == i, ]
      for (t in terms) if (is.factor(dd[[t]])) tr[[t]] = droplevels(tr[[t]])
      fit = lm(f, tr)
      ok = Reduce(`&`, lapply(terms, function(t) if (is.factor(dd[[t]])) te[[t]] %in% levels(tr[[t]]) else rep(TRUE, nrow(te))))
      p = rep(mean(tr$y), nrow(te))
      if (any(ok)) { te2 = te[ok, ]; for (t in terms) if (is.factor(dd[[t]])) te2[[t]] = factor(as.character(te2[[t]]), levels(tr[[t]]))
                     p[ok] = predict(fit, te2) }
      pred[fold == i] = p
    }
    out[r] = 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
  }
  mean(out)
}
res = do.call(rbind, lapply(names(short), function(v) do.call(rbind, lapply(names(cat_sets), function(cs) {
  s = cat_sets[[cs]]; dd = d[!is.na(d[[v]]), ]; y = dd[[v]]
  fit = lm(reformulate(s$terms, "y"), cbind(dd, y = y)); sm = summary(fit); fs = sm$fstatistic
  data.frame(variable = v, label = short[[v]], categorization = cs, group = s$group, n = nrow(dd),
             df = unname(fs[2]), adj_r2 = sm$adj.r.squared, p = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)),
             cv_r2 = cv_r2(y, dd, s$terms))
}))))
# d15N: on the sites that have it, leaf properties with and without d15N
d15 = do.call(rbind, lapply(names(short), function(v) {
  dd = d[!is.na(d[[v]]) & !is.na(d$d15N), ]; dd$y = dd[[v]]
  a = summary(lm(y ~ leaf_C + leaf_N + leaf_CN + d13C + LMA + LWC, dd)); b = summary(lm(y ~ leaf_C + leaf_N + leaf_CN + d13C + LMA + LWC + d15N, dd))
  c1 = summary(lm(y ~ d15N, dd))
  data.frame(variable = v, label = short[[v]], n = nrow(dd), adj_r2_without_d15N = a$adj.r.squared,
             adj_r2_with_d15N = b$adj.r.squared, adj_r2_d15N_alone = c1$adj.r.squared,
             p_d15N_alone = coef(c1)["d15N", 4])
}))
wt(cbind(d15[, 1:3], round(d15[, 4:6], 3), p_d15N_alone = signif(d15$p_d15N_alone, 3)), "leaf_d15N_subset.tsv")

# ---- multivariate: RDA on all 13 standardized variables ---------------------------------------------------------
dm = d[complete.cases(d[, names(short)]), ]; Y = scale(dm[, names(short)])
mv = do.call(rbind, lapply(names(cat_sets), function(cs) {
  s = cat_sets[[cs]]; r = vegan::rda(Y ~ ., data = dm[, s$terms, drop = FALSE])
  a = vegan::anova.cca(r, permutations = 999)
  data.frame(variable = "all", label = "All 13 (RDA)", categorization = cs, group = s$group, n = nrow(dm), df = a$Df[1],
             adj_r2 = vegan::RsquareAdj(r)$adj.r.squared, p = a$`Pr(>F)`[1], cv_r2 = NA)
}))
res = rbind(mv, res)
res$q = p.adjust(res$p, "BH")
wt(cbind(res[, 1:6], adj_r2 = round(res$adj_r2, 4), p = signif(res$p, 3), q = signif(res$q, 3), cv_r2 = round(res$cv_r2, 4)),
   "plant_variance_explained.tsv")

# ---- partition: species versus leaf properties --------------------------------------------------------------
lterms = cat_sets[["Leaf properties"]]$terms
vp1 = function(y, dd) { f = vegan::varpart(y, ~ species, reformulate(lterms), data = dd)$part$indfract$Adj.R.square
  c(species_only = f[1], shared = f[2], leaf_only = f[3]) }
vp = rbind(data.frame(variable = "all", label = "All 13 (RDA)", n = nrow(dm), t(vp1(Y, dm))),
           do.call(rbind, lapply(names(short), function(v) { dd = d[!is.na(d[[v]]), ]
             data.frame(variable = v, label = short[[v]], n = nrow(dd), t(vp1(dd[[v]], dd))) })))
vp$unexplained = 1 - vp$species_only - vp$shared - vp$leaf_only
wt(cbind(vp[, 1:3], round(vp[, 4:7], 4)), "partition_species_vs_leaf.tsv")

# ---- figures -------------------------------------------------------------------------------------------------
ord_rows = c("All 13 (RDA)", res[res$categorization == "Species" & res$variable != "all", ][order(-res$adj_r2[res$categorization == "Species" & res$variable != "all"]), "label"])
fd = res; fd$label = factor(fd$label, rev(ord_rows)); fd$categorization = factor(fd$categorization, names(cat_sets))
fd$group = factor(fd$group, unique(sapply(cat_sets, `[[`, "group")))
fd$txt = ifelse(fd$adj_r2 < 0.005, "0", sprintf("%.0f", 100 * fd$adj_r2)); fd$sig = fd$q < 0.05
p = ggplot(fd, aes(categorization, label)) +
  geom_tile(aes(fill = pmax(adj_r2, 0)), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = txt, colour = sig, fontface = ifelse(sig, "bold", "plain")), size = 3.3) +
  scale_fill_gradient(low = "#f4f7fb", high = "#1c5fae", labels = scales::percent, name = "Variance explained (adjusted R2)",
                      limits = c(0, max(fd$adj_r2)), guide = guide_colourbar(barwidth = unit(14, "lines"), barheight = unit(0.6, "lines"))) +
  scale_colour_manual(values = c(`TRUE` = ink, `FALSE` = "#9a9a9a"), guide = "none") +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  geom_hline(yintercept = length(ord_rows) - 0.5, colour = ink, linewidth = 0.4) +
  labs(x = NULL, y = NULL, title = "How much of each soil variable do plants explain?",
       caption = sprintf("Numbers: %% of variance (adjusted R2), %d sites with all plant information. Bold: q < 0.05 (Benjamini-Hochberg); grey: not significant.\nTop row: all 13 soil variables together (redundancy analysis, %d complete sites).", nrow(d), nrow(dm))) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, colour = ink), axis.text.y = element_text(colour = ink),
        panel.grid = element_blank(), strip.text = element_text(face = "bold", size = 11), panel.spacing = unit(8, "pt"),
        plot.caption = element_text(colour = ink2, hjust = 0, size = 9))
save_fig(p, "01_plant_variance_explained", 10, 7)

cvd = res[res$variable != "all", ]; cvd$label = factor(cvd$label, rev(ord_rows[-1])); cvd$categorization = factor(cvd$categorization, names(cat_sets))
p = ggplot(cvd, aes(y = label)) +
  geom_vline(xintercept = 0, colour = "#c8c8c8") +
  geom_segment(aes(x = cv_r2, xend = adj_r2, yend = label), colour = "#b4b4b4", linewidth = 0.6) +
  geom_point(aes(x = adj_r2, colour = "Adjusted R2 (in-sample)"), size = 2.2) +
  geom_point(aes(x = cv_r2, colour = "Cross-validated R2 (new sites)"), size = 2.2) +
  scale_colour_manual(values = c("#257de0", "#f47230"), name = NULL) +
  scale_x_continuous(labels = scales::percent) + coord_cartesian(xlim = c(min(cvd$cv_r2, -0.05), NA)) +
  facet_wrap(~ categorization, nrow = 2) +
  labs(x = "Variance explained", y = NULL, title = "Does the plant signal hold for sites not used to fit it?") +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold"), panel.spacing = unit(10, "pt"))
save_fig(p, "02_adjusted_vs_crossvalidated", 13, 7)

vl = melt(as.data.table(vp)[, .(label, species_only, shared, leaf_only)], id.vars = "label")
vl[, value := pmax(value, 0)]
vl[, variable := factor(variable, rev(c("species_only", "shared", "leaf_only")), rev(c("Species only", "Shared (species and leaf)", "Leaf properties only")))]
vl[, label := factor(label, rev(ord_rows))]
p = ggplot(vl, aes(value, label, fill = variable)) + geom_col(width = 0.7, colour = "white", linewidth = 0.5) +
  scale_fill_manual(values = c("Species only" = "#257de0", "Shared (species and leaf)" = "#9cc3ef", "Leaf properties only" = "#f47230"),
                    breaks = c("Species only", "Shared (species and leaf)", "Leaf properties only"), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Variance explained (adjusted R2)", y = NULL, title = "Species identity versus measured leaf properties",
       subtitle = "Does measuring the leaf capture what knowing the species explains?") +
  theme(panel.grid.major.y = element_blank())
save_fig(p, "03_species_vs_leaf_partition", 8.5, 5.5)

# ---- provenance ------------------------------------------------------------------------------------------------
md5 = function(f) unname(tools::md5sum(file.path(repo, f)))
write_json(list(script = "scripts/er18_soil_plant_variance.R", run = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                inputs = lapply(inputs, function(f) list(path = f, md5 = md5(f))), sites = nrow(d), sites_multivariate = nrow(dm),
                R = R.version.string, vegan = as.character(packageVersion("vegan"))),
           file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat("done\n")
