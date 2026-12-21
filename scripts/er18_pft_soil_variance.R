### ER 2018 NEON: how much of the measured soil properties do the plant functional groups and the leaf traits explain?
### Input:  results/soil_variance_pca/soil_qc_transformed.tsv (er18_soil_variance_pca.R: 13 soil variables after QC,
###           log10-transformed except bulk density and pH), one row per site
###         results/plant_functional_groups/plant_functional_groups.tsv (er18_plant_functional_groups.R: PFT and fine PFT
###           of the plant sampled at each site)
###         data/ER18/ER_2018_NEON_leaf-traits.csv (leaf properties measured on the sampled plant)
### Output: results/plant_functional_groups/soil_covariance/ (tables .tsv, figures .pdf and .png, run.source.json)
###
### Plant predictors (each site has one sampled plant):
###   PFT (7), fine PFT (11), fine PFT + tree species (13: fine PFT with the tree groups split into their species)
###   leaf traits: leaf C, leaf N, leaf C:N, d13C, leaf mass per area, leaf water content (standardized, additive linear
###     model). Leaf d15N is not used (it records the site's N cycle rather than the plant, and is missing at 101 sites).
###   PFT + leaf traits, fine PFT + tree species + leaf traits: both together
###   species (68): reference for how much plant identity can explain at most
### Sites: the same sites for every predictor set (PFT and all 6 leaf traits present).
###
### For each soil variable and predictor set:
###   adj_r2  adjusted R2 of the linear model (share of the soil variable's variance explained, corrected for the number
###           of groups or predictors); p, q: F test, Benjamini-Hochberg q over all tests
###   cv_r2   out-of-sample R2, 10-fold cross-validation repeated 20 times; a site whose group is absent from the
###           training folds is predicted from the rest of the model (its group term dropped: training mean)
### Multivariate: redundancy analysis of all 13 standardized soil variables (complete sites), adjusted R2 and
###   permutation test (999).
### Partition: PFT versus leaf traits (vegan::varpart), per soil variable and multivariate: what the group alone explains,
###   what the leaf traits alone explain, and what they share.
### Sampling area is deliberately not included. Plants are not placed at random, so part of what they explain may be
###   location (site conditions that also select the plants); the numbers are associations, not plant effects.
### Association between the two sets, leaf traits (6) and soil (13), on the sites with both complete and coordinates:
###   Mantel        Pearson and Spearman correlation of the site-by-site Euclidean distances (scaled variables); partial
###                 Mantel controlling for geographic distance
###   RV            RV coefficient (ade4::RV.rtest), symmetric matrix correlation (co-inertia)
###   RDA           soil explained by leaf traits, adjusted R2 (directional, a share of variance)
###   Each also with space removed: spatial predictors are PCNM eigenvectors of the site coordinates (vegan::pcnm,
###   positive eigenvalues), forward-selected on the soil matrix (vegan::ordiR2step); both matrices are residualized
###   on them for RV, RDA becomes a partial RDA, Mantel a partial Mantel on geographic distance.
###   All permutation tests use 999 free permutations. Nearby sites share vegetation and soil, so the tests without
###   space removed overstate the leaf-soil link.
###   Variance partition: leaf traits, PFT and space on the soil matrix (vegan::varpart).
### Figures: 01 variance explained per soil variable and predictor set (heatmap); 02 PFT versus leaf traits partition;
###   03 cross-validated R2; 04 leaf-soil association with and without space; 05 leaf traits, PFT and space partition;
###   06 co-inertia of leaf traits and soil (variables on the co-inertia axes) and RDA (soil variance explained by the
###   leaf traits, shared with the PFT or beyond it). Drivers table: co-inertia with regularized and sparse CCA checks.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(jsonlite); library(ade4); library(vegan) })   # ade4 and vegan attached: coinertia and ordiR2step refit by name
args = commandArgs(trailingOnly = FALSE); script = sub("^--file=", "", grep("^--file=", args, value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inputs = c(soil = "results/soil_variance_pca/soil_qc_transformed.tsv", pft = "results/plant_functional_groups/plant_functional_groups.tsv",
           leaf = "data/ER18/ER_2018_NEON_leaf-traits.csv", coords = "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv")
out_dir = file.path(repo, "results/plant_functional_groups/soil_covariance"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
wt = function(d, f) fwrite(d, file.path(out_dir, f), sep = "\t", na = "NA")
ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
          legend.position = "top"))
save_fig = function(p, name, w, h) { ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }

# ---- data -----------------------------------------------------------------------------------------------------
soil = fread(file.path(repo, inputs["soil"]), data.table = FALSE)
pf = fread(file.path(repo, inputs["pft"]), data.table = FALSE)
leaf = fread(file.path(repo, inputs["leaf"]), data.table = FALSE)
short = c(bd = "Bulk density", vwc = "Water content", mbc = "Microbial C", mbn = "Microbial N",
          doc = "Extractable org. C", tn_ext = "Total extractable N", no3 = "Nitrate", nh4 = "Ammonium",
          don = "Dissolved org. N", ph = "pH", toc = "TOC", tic = "TIC", n = "Total N")
stopifnot(all(names(short) %in% names(soil)))
lf = c(leaf_C = "Leaf_C_weight_percent", leaf_N = "Leaf_N_weight_percent", leaf_CN = "CN", d13C = "d13C",
       LMA = "Leaf_LMA_gm2", LWC = "Leaf_LWC_per")
for (k in names(lf)) pf[[k]] = as.numeric(leaf[[lf[[k]]]][match(pf$SampleSiteCode, leaf$SampleSiteCode)])
pf$pft_fine_tree = ifelse(pf$level1 %in% "Tree", pf$species, pf$pft_fine)

sets = list(
  "PFT"                         = list(group = "Groups", terms = "pft"),
  "Fine PFT"                    = list(group = "Groups", terms = "pft_fine"),
  "Fine PFT + tree sp."         = list(group = "Groups", terms = "pft_fine_tree"),
  "Leaf traits"                 = list(group = "Leaf traits", terms = names(lf)),
  "PFT + leaf traits"           = list(group = "Both", terms = c("pft", names(lf))),
  "Fine PFT + tree sp. + leaf traits" = list(group = "Both", terms = c("pft_fine_tree", names(lf))),
  "Species"                     = list(group = "Reference", terms = "species"))
fac = c("pft", "pft_fine", "pft_fine_tree", "species")
d = merge(soil, pf, by = "SampleSiteCode")
d = d[complete.cases(d[, c(fac, names(lf))]), ]
for (k in fac) d[[k]] = factor(d[[k]])
for (k in names(lf)) d[[k]] = as.numeric(scale(d[[k]]))
cat(sprintf("sites with PFT and all 6 leaf traits: %d of %d soil sites\n", nrow(d), nrow(soil)))
n_pred = function(s) sum(sapply(s$terms, function(t) if (is.factor(d[[t]])) nlevels(d[[t]]) - 1 else 1))
wt(data.frame(predictor_set = names(sets), group = sapply(sets, `[[`, "group"), terms = sapply(sets, function(s) paste(s$terms, collapse = " + ")),
              model_df = sapply(sets, n_pred), sites = nrow(d)), "predictor_sets.tsv")

# ---- univariate: adjusted R2, F test, cross-validated R2 -------------------------------------------------------
cv_r2 = function(y, dd, terms, k = 10, reps = 20) {
  f = reformulate(terms, "y"); dd$y = y; n = nrow(dd); out = numeric(reps)
  for (r in seq_len(reps)) {
    fold = sample(rep_len(1:k, n)); pred = numeric(n)
    for (i in 1:k) {
      tr = dd[fold != i, ]; te = dd[fold == i, ]
      ft = intersect(terms, fac); for (t in ft) tr[[t]] = droplevels(tr[[t]])
      fit = lm(f, tr)
      ok = Reduce(`&`, lapply(ft, function(t) te[[t]] %in% levels(tr[[t]])), rep(TRUE, nrow(te)))
      p = rep(NA_real_, nrow(te))
      if (any(ok)) { te2 = te[ok, ]; for (t in ft) te2[[t]] = factor(as.character(te2[[t]]), levels(tr[[t]])); p[ok] = predict(fit, te2) }
      if (any(!ok)) { nt = setdiff(terms, ft)        # unseen group: model without the group term
        p[!ok] = if (length(nt)) predict(lm(reformulate(nt, "y"), tr), te[!ok, ]) else mean(tr$y) }
      pred[fold == i] = p
    }
    out[r] = 1 - sum((y - pred)^2) / sum((y - mean(y))^2)
  }
  mean(out)
}
res = do.call(rbind, lapply(names(short), function(v) do.call(rbind, lapply(names(sets), function(cs) {
  s = sets[[cs]]; dd = d[!is.na(d[[v]]), ]; y = dd[[v]]
  sm = summary(lm(reformulate(s$terms, "y"), cbind(dd, y = y))); fs = sm$fstatistic
  data.frame(variable = v, label = short[[v]], predictor_set = cs, group = s$group, n = nrow(dd), df = unname(fs[2]),
             adj_r2 = sm$adj.r.squared, p = unname(pf(fs[1], fs[2], fs[3], lower.tail = FALSE)), cv_r2 = cv_r2(y, dd, s$terms))
}))))

# ---- multivariate: RDA on all 13 standardized soil variables -----------------------------------------------------
dm = d[complete.cases(d[, names(short)]), ]; Y = scale(dm[, names(short)])
mv = do.call(rbind, lapply(names(sets), function(cs) {
  s = sets[[cs]]; r = vegan::rda(Y ~ ., data = dm[, s$terms, drop = FALSE]); a = vegan::anova.cca(r, permutations = 999)
  data.frame(variable = "all", label = "All 13 (RDA)", predictor_set = cs, group = s$group, n = nrow(dm), df = a$Df[1],
             adj_r2 = vegan::RsquareAdj(r)$adj.r.squared, p = a$`Pr(>F)`[1], cv_r2 = NA)
}))
res = rbind(mv, res); res$q = p.adjust(res$p, "BH")
wt(cbind(res[, 1:6], adj_r2 = round(res$adj_r2, 4), p = signif(res$p, 3), q = signif(res$q, 3), cv_r2 = round(res$cv_r2, 4)),
   "soil_variance_explained.tsv")

# ---- partition: PFT versus leaf traits ---------------------------------------------------------------------------
vp1 = function(y, dd, g) { f = vegan::varpart(y, reformulate(g), reformulate(names(lf)), data = dd)$part$indfract$Adj.R.square
  c(group_only = f[1], leaf_only = f[2], shared = f[3]) }   # indfract rows: [a] X1 only, [b] X2 only, [c] shared, [d] residual
vp = do.call(rbind, lapply(c("pft", "pft_fine_tree"), function(g) {
  z = rbind(data.frame(variable = "all", label = "All 13 (RDA)", n = nrow(dm), t(vp1(Y, dm, g))),
            do.call(rbind, lapply(names(short), function(v) { dd = d[!is.na(d[[v]]), ]
              data.frame(variable = v, label = short[[v]], n = nrow(dd), t(vp1(dd[[v]], dd, g))) })))
  cbind(groups = c(pft = "PFT", pft_fine_tree = "Fine PFT + tree sp.")[[g]], z) }))
vp$unexplained = 1 - vp$group_only - vp$shared - vp$leaf_only
vp = vp[, c("groups", "variable", "label", "n", "group_only", "shared", "leaf_only", "unexplained")]
wt(cbind(vp[, 1:4], round(vp[, 5:8], 4)), "partition_pft_vs_leaf.tsv")

# ---- figures -------------------------------------------------------------------------------------------------
# rows: all 13 together on top, then soil variables by how much PFT + leaf traits explain
best = res[res$predictor_set == "PFT + leaf traits" & res$variable != "all", ]
rows = c("All 13 (RDA)", best$label[order(-best$adj_r2)])

# 01: heatmap of adjusted R2 (numbers in %); bold where q < 0.05, grey where not significant
fd = res; fd$label = factor(fd$label, rev(rows)); fd$predictor_set = factor(fd$predictor_set, names(sets))
fd$group = factor(fd$group, unique(sapply(sets, `[[`, "group")))
fd$txt = ifelse(fd$adj_r2 < 0.005, "0", sprintf("%.0f", 100 * fd$adj_r2)); fd$sig = fd$q < 0.05
p1 = ggplot(fd, aes(predictor_set, label)) +
  geom_tile(aes(fill = pmax(adj_r2, 0)), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt, colour = sig, fontface = ifelse(sig, "bold", "plain")), size = 3.3) +
  scale_fill_gradient(low = "#f4f7fb", high = "#6b9ee3", labels = scales::percent, name = "Adjusted R2", limits = c(0, max(fd$adj_r2)),
                      guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(6, "lines"))) +
  scale_colour_manual(values = c(`TRUE` = ink, `FALSE` = "#a0a0a0"), guide = "none") +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  geom_hline(yintercept = length(rows) - 0.5, colour = ink, linewidth = 0.4) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, colour = ink, face = "bold", size = 10),
        axis.text.y = element_text(colour = ink, face = "bold", size = 10), panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 10), panel.spacing = unit(6, "pt"), legend.position = "right",
        legend.title = element_text(face = "bold", size = 9))
save_fig(p1, "01_soil_variance_explained", 8, 6)

# 02: partition, PFT versus leaf traits (left) and fine PFT + tree species versus leaf traits (right)
vl = melt(as.data.table(vp)[, .(groups, label, group_only, shared, leaf_only)], id.vars = c("groups", "label"))
vl[, value := pmax(value, 0)]
vl[, part := factor(fifelse(variable == "group_only", "Group only", fifelse(variable == "shared", "Shared", "Leaf traits only")),
                    rev(c("Group only", "Shared", "Leaf traits only")))]
vl[, label := factor(label, rev(rows))]; vl[, groups := factor(groups, c("PFT", "Fine PFT + tree sp."))]
p2 = ggplot(vl, aes(value, label, fill = part)) + geom_col(width = 0.7, colour = "white", linewidth = 0.4) +
  facet_wrap(~ groups) +
  scale_fill_manual(values = c("Group only" = "#2166ac", "Shared" = "#9cc3ef", "Leaf traits only" = "#f0a020"),
                    breaks = c("Group only", "Shared", "Leaf traits only"), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Variance explained (adjusted R2)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", size = 11),
        axis.text = element_text(colour = ink, face = "bold"), axis.title = element_text(face = "bold"),
        legend.text = element_text(face = "bold", size = 10))
save_fig(p2, "02_partition_pft_vs_leaf", 9, 5.5)

# 03: cross-validated R2 per soil variable
cvd = res[res$variable != "all", ]; cvd$label = factor(cvd$label, rev(rows[-1])); cvd$predictor_set = factor(cvd$predictor_set, names(sets))
col3 = setNames(c("#f0a020", "#2166ac", "#d62728", "#2ca25f", "#7b3fc4", "#e377c2", "#191919"), names(sets))
p3 = ggplot(cvd, aes(cv_r2, label, colour = predictor_set)) +
  geom_vline(xintercept = 0, colour = "#c8c8c8") +
  geom_point(size = 2.6, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = col3, name = NULL) +
  scale_x_continuous(labels = scales::percent) + coord_cartesian(xlim = c(max(min(cvd$cv_r2), -0.2), NA)) +
  labs(x = "Cross-validated R2 (variance explained at sites not used to fit)", y = NULL) +
  guides(colour = guide_legend(nrow = 3, override.aes = list(size = 3.5))) +
  theme(panel.grid.major.y = element_line(colour = "#ececec"), panel.grid.minor = element_blank(),
        axis.text = element_text(colour = ink, face = "bold"), axis.title = element_text(face = "bold"),
        legend.text = element_text(face = "bold", size = 10))
save_fig(p3, "03_crossvalidated", 9, 7)

# ---- association between the leaf-trait set and the soil set ------------------------------------------------------
crd = fread(file.path(repo, inputs["coords"]), data.table = FALSE)[, c("SampleSiteCode", "Latitude", "Longitude")]
da = merge(d[complete.cases(d[, names(short)]), ], crd, by = "SampleSiteCode")
da = da[complete.cases(da[, c("Latitude", "Longitude")]), ]
L = scale(da[, names(lf)]); S = scale(da[, names(short)])
# coordinates in km (equirectangular; the area is a few km across)
xy = cbind(x = (da$Longitude - mean(da$Longitude)) * 111.32 * cos(mean(da$Latitude) * pi / 180), y = (da$Latitude - mean(da$Latitude)) * 110.57)
geo = dist(xy)
pc = vegan::pcnm(geo); sp_all = as.data.frame(pc$vectors)   # pcnm keeps the positive-eigenvalue vectors
sel = vegan::ordiR2step(vegan::rda(S ~ 1, data = sp_all), scope = formula(vegan::rda(S ~ ., data = sp_all)), R2scope = TRUE,
                        permutations = 999, trace = FALSE)
sp = sp_all[, attr(terms(sel), "term.labels"), drop = FALSE]
cat(sprintf("association: %d sites; %d PCNM with positive eigenvalue, %d selected\n", nrow(da), ncol(sp_all), ncol(sp)))
resid_on = function(M, X) { M = as.matrix(M); M - fitted(lm(M ~ ., data = X)) }
Lr = resid_on(L, sp); Sr = resid_on(S, sp)
set.seed(1)
m1 = vegan::mantel(dist(L), dist(S), method = "pearson", permutations = 999)
m2 = vegan::mantel(dist(L), dist(S), method = "spearman", permutations = 999)
m3 = vegan::mantel.partial(dist(L), dist(S), geo, method = "pearson", permutations = 999)
mg = vegan::mantel(dist(S), geo, permutations = 999); ml = vegan::mantel(dist(L), geo, permutations = 999)
rv1 = ade4::RV.rtest(as.data.frame(L), as.data.frame(S), nrepet = 999); rv2 = ade4::RV.rtest(as.data.frame(Lr), as.data.frame(Sr), nrepet = 999)
r1 = vegan::rda(S ~ ., data = as.data.frame(L)); a1 = vegan::anova.cca(r1, permutations = 999)
r2 = vegan::rda(S, as.data.frame(L), sp); a2 = vegan::anova.cca(r2, permutations = 999)
adj_partial = vegan::varpart(S, as.data.frame(L), sp)$part$indfract$Adj.R.square[1]
assoc = data.frame(
  test = c("Mantel (Pearson)", "Mantel (Spearman)", "RV coefficient", "RDA (adjusted R2)",
           "Partial Mantel | geographic distance", "RV coefficient, space removed", "Partial RDA | space (adjusted R2)"),
  space_removed = rep(c(FALSE, TRUE), c(4, 3)),
  statistic = c(m1$statistic, m2$statistic, rv1$obs, vegan::RsquareAdj(r1)$adj.r.squared,
                m3$statistic, rv2$obs, adj_partial),
  p = c(m1$signif, m2$signif, rv1$pvalue, a1$`Pr(>F)`[1], m3$signif, rv2$pvalue, a2$`Pr(>F)`[1]),
  sites = nrow(da))
wt(cbind(assoc[, 1:2], statistic = round(assoc$statistic, 4), p = signif(assoc$p, 3), sites = assoc$sites), "leaf_soil_association.tsv")
wt(data.frame(check = c("Mantel: soil distance vs geographic distance", "Mantel: leaf-trait distance vs geographic distance"),
              r = round(c(mg$statistic, ml$statistic), 4), p = c(mg$signif, ml$signif)), "spatial_structure.tsv")
# variance partition of the soil matrix: leaf traits, PFT, space
v3 = vegan::varpart(S, as.data.frame(L), ~ pft, sp, data = da)
fr = v3$part$indfract; fr$fraction = c("Leaf only", "PFT only", "Space only", "Leaf + PFT", "PFT + space", "Leaf + space",
                                       "Leaf + PFT + space", "Unexplained")
wt(data.frame(fraction = fr$fraction, adj_r2 = round(fr$Adj.R.square, 4)), "partition_leaf_pft_space.tsv")

# 04: association statistics, with and without space
assoc$what = sub(",? ?(space removed|\\| .*)$", "", sub(" \\(adjusted R2\\)", "", assoc$test)); assoc$what[assoc$test == "Partial Mantel | geographic distance"] = "Mantel (Pearson)"
assoc$what[assoc$test == "Partial RDA | space (adjusted R2)"] = "RDA"; assoc$what[assoc$what == "RDA (adjusted R2)"] = "RDA"
assoc$what = factor(assoc$what, rev(c("Mantel (Pearson)", "Mantel (Spearman)", "RV coefficient", "RDA")),
                    rev(c("Mantel r (Pearson)", "Mantel r (Spearman)", "RV coefficient", "RDA adjusted R2")))
assoc$space = factor(ifelse(assoc$space_removed, "Space removed", "Space not removed"), c("Space not removed", "Space removed"))
assoc$lab = sprintf("%.2f%s", assoc$statistic, ifelse(assoc$p <= 0.001, " ***", ifelse(assoc$p <= 0.01, " **", ifelse(assoc$p <= 0.05, " *", " ns"))))
p4 = ggplot(assoc, aes(statistic, what, colour = space)) +
  geom_vline(xintercept = 0, colour = "#c8c8c8") +
  geom_point(size = 3.5, position = position_dodge(width = 0.55)) +
  geom_text(aes(label = lab), position = position_dodge(width = 0.55), hjust = -0.25, size = 3.4, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c("Space not removed" = "#9e9e9e", "Space removed" = "#2166ac"), name = NULL) +
  scale_x_continuous(limits = c(0, max(assoc$statistic) * 1.3), expand = expansion(mult = c(0.01, 0))) +
  labs(x = sprintf("Leaf traits - soil association (%d sites)", nrow(da)), y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(colour = ink, face = "bold", size = 11),
        axis.title = element_text(face = "bold"), legend.text = element_text(face = "bold", size = 11))
save_fig(p4, "04_leaf_soil_association", 8, 4)

# 05: partition of the soil matrix among leaf traits, PFT and space
fr$fraction = factor(fr$fraction, rev(fr$fraction)); fp = fr[fr$fraction != "Unexplained", ]
p5 = ggplot(fp, aes(pmax(Adj.R.square, 0), fraction)) + geom_col(fill = "#6b9ee3", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f %%", 100 * Adj.R.square)), hjust = -0.15, size = 3.6, fontface = "bold", colour = ink) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.2))) +
  labs(x = sprintf("Share of the 13 soil variables (adjusted R2; %.0f %% unexplained)", 100 * fr$Adj.R.square[8]), y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(colour = ink, face = "bold", size = 11), axis.title = element_text(face = "bold"))
save_fig(p5, "05_partition_leaf_pft_space", 7.5, 4)


# ---- how much do the two sets covary, and what drives it ----------------------------------------------------------
# Main: co-inertia analysis (ade4) of the scaled leaf traits (6) and soil (13): RV coefficient with permutation test,
# standardized RV (FactoMineR::coeffRV, corrects RV for the number of variables and sites), share of co-inertia per
# axis, and the drivers: each variable's correlation with its own set's co-inertia axis 1 (structure correlation),
# with 95 % bootstrap intervals (500 resamples of sites).
# Checks: regularized CCA (ridge shrinkage of each set's correlation matrix toward the identity; shrinkage chosen by
# 10-fold cross-validation of the held-out canonical correlation; permutation test re-tunes the shrinkage each time)
# and sparse CCA (penalized matrix decomposition, Witten et al. 2009; penalties chosen by permutation; bootstrap
# selection frequency). Both with and without space removed (residuals on the selected PCNM vectors).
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
  X = scale(X); Y = scale(Y); folds = sample(rep(1:10, length.out = nrow(X)))
  best = rcca_tune(X, Y, folds); f = rcca_fit(X, Y, best$lx, best$ly)
  nul = replicate(nperm, rcca_tune(X, Y[sample(nrow(Y)), ], folds)$cv)
  list(lx = best$lx, ly = best$ly, r_in = cor(X %*% f$a, Y %*% f$b)[1], r_cv = best$cv, p = (sum(nul >= best$cv) + 1) / (nperm + 1),
       sx = cor(X, X %*% f$a)[, 1], sy = cor(Y, X %*% f$a)[, 1] * 0 + cor(Y, Y %*% f$b)[, 1]) }
coin_run = function(X, Y) {
  dx = dudi.pca(as.data.frame(X), scannf = FALSE, nf = ncol(X)); dy = dudi.pca(as.data.frame(Y), scannf = FALSE, nf = ncol(Y))
  ci = coinertia(dx, dy, scannf = FALSE, nf = 2); rt = randtest(ci, nrepet = nperm)
  rv = FactoMineR::coeffRV(scale(X), scale(Y))
  list(ci = ci, rv = ci$RV, p = rt$pvalue, rvstd = rv$rvstd, share = ci$eig[1:2] / sum(ci$eig),
       r_axis = cor(ci$lX[, 1], ci$lY[, 1])) }
# sparse CCA (Witten PMD)
soft = function(x, d) sign(x) * pmax(abs(x) - d, 0)
l2n = function(x) { n = sqrt(sum(x^2)); if (n == 0) x else x / n }
bsearch = function(a, s) { if (sum(abs(l2n(a))) <= s) return(0); lo = 0; hi = max(abs(a))
  for (i in 1:60) { m = (lo + hi) / 2; if (sum(abs(l2n(soft(a, m)))) < s) hi = m else lo = m }; (lo + hi) / 2 }
scca_fit = function(X, Y, cx, cy) {
  C = crossprod(X, Y); v = svd(C, nu = 0, nv = 1)$v[, 1]; sx = max(1, cx * sqrt(ncol(X))); sy = max(1, cy * sqrt(ncol(Y)))
  for (i in 1:50) { a = drop(C %*% v); u = l2n(soft(a, bsearch(a, sx))); b = drop(crossprod(C, u)); v = l2n(soft(b, bsearch(b, sy))) }
  list(u = setNames(u, colnames(X)), v = setNames(v, colnames(Y)), r = cor(X %*% u, Y %*% v)[1]) }
scca_run = function(X, Y) {
  X = scale(X); Y = scale(Y); pen = c(0.3, 0.5, 0.7); grid = expand.grid(cx = pen, cy = pen)
  grid$z = apply(grid, 1, function(g) { r0 = scca_fit(X, Y, g[1], g[2])$r
    rp = replicate(25, scca_fit(X[sample(nrow(X)), ], Y, g[1], g[2])$r); (r0 - mean(rp)) / sd(rp) })
  g = grid[which.max(grid$z), ]; f = scca_fit(X, Y, g$cx, g$cy)
  bs = replicate(nb, { i = sample(nrow(X), replace = TRUE); b = scca_fit(X[i, ], Y[i, ], g$cx, g$cy); c(b$u != 0, b$v != 0) })
  list(cx = g$cx, cy = g$cy, r = f$r, u = f$u, v = f$v, freq = rowMeans(bs)) }

cat("co-inertia ...\n"); co1 = coin_run(L, S); co2 = coin_run(Lr, Sr)
cat("regularized CCA ...\n"); rc1 = rcca_run(L, S); rc2 = rcca_run(Lr, Sr)
cat("sparse CCA ...\n"); sc1 = scca_run(L, S)

# co-inertia drivers with bootstrap intervals; axis oriented so that leaf N is positive
ci = co1$ci; sgn = sign(cor(L[, "leaf_N"], ci$lX[, 1]))
stx = sgn * cor(L, ci$lX[, 1])[, 1]; sty = sgn * cor(S, ci$lY[, 1])[, 1]
bs = replicate(nb, { i = sample(nrow(L), replace = TRUE)
  b = coinertia(dudi.pca(as.data.frame(L[i, ]), scannf = FALSE, nf = 6), dudi.pca(as.data.frame(S[i, ]), scannf = FALSE, nf = 13), scannf = FALSE, nf = 1)
  s = c(cor(L[i, ], b$lX[, 1])[, 1], cor(S[i, ], b$lY[, 1])[, 1]); if (cor(s, c(stx, sty)) < 0) -s else s })
ci95 = t(apply(bs, 1, quantile, c(0.025, 0.975)))
rs = sign(cor(rc1$sx, stx))
drv = data.frame(set = rep(c("Leaf traits", "Soil"), c(ncol(L), ncol(S))), variable = c(colnames(L), colnames(S)),
                 label = c(c(leaf_C = "Leaf C", leaf_N = "Leaf N", leaf_CN = "Leaf C:N", d13C = "Leaf d13C", LMA = "Leaf mass per area", LWC = "Leaf water content")[colnames(L)],
                           short[colnames(S)]),
                 coinertia_r = c(stx, sty), lo = ci95[, 1], hi = ci95[, 2],
                 cross_r = c(sgn * cor(L, ci$lY[, 1])[, 1], sgn * cor(S, ci$lX[, 1])[, 1]),
                 rcca_r = rs * c(rc1$sx, rc1$sy), scca_weight = c(sign(cor(sc1$u, stx)) * sc1$u, sign(cor(sc1$u, stx)) * sc1$v), scca_freq = sc1$freq)
wt(cbind(drv[, 1:3], round(drv[, 4:10], 3)), "covariation_drivers.tsv")
cov_sum = data.frame(
  analysis = c(rep("Co-inertia", 5), rep("Regularized CCA", 5), rep("Sparse CCA", 3)),
  statistic = c("RV", "Standardized RV", "Share of co-inertia, axis 1", "Share of co-inertia, axis 2", "Correlation of paired axis-1 scores",
                "First canonical r, in-sample", "First canonical r, cross-validated", "Shrinkage leaf", "Shrinkage soil", "Permutation p (cross-validated r)",
                "First canonical r", "Leaf traits kept", "Soil variables kept"),
  space_not_removed = c(co1$rv, co1$rvstd, co1$share, co1$r_axis, rc1$r_in, rc1$r_cv, rc1$lx, rc1$ly, rc1$p, sc1$r, sum(sc1$u != 0), sum(sc1$v != 0)),
  space_removed = c(co2$rv, co2$rvstd, co2$share, co2$r_axis, rc2$r_in, rc2$r_cv, rc2$lx, rc2$ly, rc2$p, NA, NA, NA))
cov_sum$p = c(co1$p, NA, NA, NA, NA, NA, rc1$p, NA, NA, NA, NA, NA, NA); cov_sum$p_space_removed = c(co2$p, NA, NA, NA, NA, NA, rc2$p, NA, NA, NA, NA, NA, NA)
wt(cbind(cov_sum[, 1:2], round(cov_sum[, 3:4], 4), cov_sum[, 5:6]), "covariation_summary.tsv")

# ---- RDA: soil explained by leaf traits -------------------------------------------------------------------------
# What co-inertia cannot give: a direction and a share of the soil variance. Forward selection of the leaf traits
# (ordiR2step, stops at the full model's adjusted R2), marginal test of each trait given the others, test of each RDA
# axis, and the split of each soil variable's leaf-trait R2 into the part shared with the PFT and the part beyond it.
rL = as.data.frame(L)
fsel = ordiR2step(rda(S ~ 1, data = rL), scope = formula(rda(S ~ ., data = rL)), R2scope = TRUE, permutations = 999, trace = FALSE)
mg = anova.cca(r1, by = "margin", permutations = 999); ax = anova.cca(r1, by = "axis", permutations = 999)
fs_tab = fsel$anova; fs_tab = fs_tab[rownames(fs_tab) != "<All variables>", , drop = FALSE]
rda_tab = rbind(
  data.frame(test = "Forward selection", term = sub("^\\+ ", "", rownames(fs_tab)), df = fs_tab$Df, F = fs_tab$F, p = fs_tab$`Pr(>F)`,
             adj_r2_cumulative = fs_tab$R2.adj, share_of_soil_variance = NA),
  data.frame(test = "Marginal (given the other traits)", term = rownames(mg)[rownames(mg) != "Residual"], df = mg$Df[rownames(mg) != "Residual"],
             F = mg$F[rownames(mg) != "Residual"], p = mg$`Pr(>F)`[rownames(mg) != "Residual"], adj_r2_cumulative = NA,
             share_of_soil_variance = mg$Variance[rownames(mg) != "Residual"] / r1$tot.chi),
  data.frame(test = "RDA axis", term = rownames(ax)[rownames(ax) != "Residual"], df = ax$Df[rownames(ax) != "Residual"],
             F = ax$F[rownames(ax) != "Residual"], p = ax$`Pr(>F)`[rownames(ax) != "Residual"], adj_r2_cumulative = NA,
             share_of_soil_variance = ax$Variance[rownames(ax) != "Residual"] / r1$tot.chi))
wt(cbind(rda_tab[, 1:3], round(rda_tab[, 4], 3), p = rda_tab$p, round(rda_tab[, 6:7], 4)), "rda_leaf_soil.tsv")
pv = do.call(rbind, lapply(c("all", colnames(S)), function(v) {
  y = if (v == "all") S else S[, v]; vp = varpart(y, ~ pft, rL, data = da)
  data.frame(variable = v, label = if (v == "all") "All 13 (RDA)" else short[[v]], leaf_total = vp$part$fract$Adj.R.square[2],
             pft_only = vp$part$indfract$Adj.R.square[1], leaf_only = vp$part$indfract$Adj.R.square[2], shared = vp$part$indfract$Adj.R.square[3]) }))
wt(cbind(pv[, 1:2], round(pv[, 3:6], 4)), "rda_leaf_vs_pft_by_variable.tsv")

# 06: co-inertia. (a) each variable's correlation with its own set's co-inertia axes 1 and 2 (leaf traits and soil on
# the same axes; the paired axes are what the two sets share). (b) RDA: share of each soil variable (and of all 13)
# explained by the leaf traits, split into the part shared with the PFT and the part beyond it.
ld = rbind(data.frame(set = "Leaf traits", label = as.character(drv$label[drv$set == "Leaf traits"]), x = stx, y = cor(L, ci$lX[, 2])[, 1]),
           data.frame(set = "Soil", label = as.character(drv$label[drv$set == "Soil"]), x = sty, y = cor(S, ci$lY[, 2])[, 1]))
set_col = c("Leaf traits" = "#009E73", "Soil" = "#D55E00")
circ = data.frame(x = cos(seq(0, 2 * pi, length.out = 200)), y = sin(seq(0, 2 * pi, length.out = 200)))
pa = ggplot(ld) +
  geom_path(data = circ, aes(x, y), colour = "#c8c8c8", linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = "#c8c8c8", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "#c8c8c8", linewidth = 0.3) +
  geom_segment(aes(0, 0, xend = x, yend = y, colour = set), linewidth = 0.9, arrow = arrow(length = unit(6, "pt"), type = "open")) +
  ggrepel::geom_label_repel(aes(x, y, label = label, colour = set), size = 3.5, fontface = "bold", seed = 1, box.padding = 0.4,
                            label.size = NA, fill = alpha("white", 0.85), label.padding = unit(1.5, "pt"), max.overlaps = Inf,
                            min.segment.length = 0.2, segment.colour = "#9e9e9e", show.legend = FALSE) +
  scale_colour_manual(values = set_col, name = NULL) + coord_equal(xlim = c(-1.05, 1.05), ylim = c(-1.05, 1.05)) +
  labs(x = sprintf("Co-inertia axis 1 (%.0f %% of co-inertia)", 100 * co1$share[1]),
       y = sprintf("Co-inertia axis 2 (%.0f %%)", 100 * co1$share[2]), title = "a") +
  theme(axis.text = element_text(colour = ink, face = "bold", size = 10), axis.title = element_text(face = "bold", size = 12),
        legend.position = "top", legend.text = element_text(face = "bold", size = 11), plot.title = element_text(face = "bold", size = 14))
pl6 = rbind(data.frame(label = pv$label, part = "Shared with PFT", value = pmax(pv$shared, 0)),
            data.frame(label = pv$label, part = "Leaf traits beyond PFT", value = pmax(pv$leaf_only, 0)))
pl6$part = factor(pl6$part, c("Shared with PFT", "Leaf traits beyond PFT"))
lev = c(pv$label[pv$variable != "all"][order(pv$leaf_total[pv$variable != "all"])], "All 13 (RDA)")
pl6$label = factor(pl6$label, lev); pv$label = factor(pv$label, lev)
pb = ggplot(pl6, aes(value, label)) +
  geom_col(aes(fill = part), width = 0.68, position = position_stack(reverse = TRUE)) +
  geom_text(data = pv, aes(x = pmax(leaf_total, pmax(shared, 0) + pmax(leaf_only, 0)), label = sprintf("%.0f %%", 100 * pmax(leaf_total, 0))),
            hjust = -0.2, size = 3.6, fontface = "bold", colour = ink) +
  geom_hline(yintercept = length(lev) - 0.5, colour = ink, linewidth = 0.4) +
  scale_fill_manual(values = c("Shared with PFT" = "#9fd8c4", "Leaf traits beyond PFT" = "#009E73"), name = NULL) +
  scale_x_continuous(labels = function(x) paste0(100 * x, " %"), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Soil variance explained by the leaf traits (RDA, adjusted R2)", y = NULL, title = "b") +
  theme(panel.grid.major.y = element_blank(), axis.text = element_text(colour = ink, face = "bold", size = 11),
        axis.title = element_text(face = "bold", size = 12), legend.position = "top", legend.text = element_text(face = "bold", size = 11),
        plot.title = element_text(face = "bold", size = 14))
p6 = patchwork::wrap_plots(pa, patchwork::plot_spacer(), pb, widths = c(1, 0.05, 0.9))
save_fig(p6, "06_coinertia_rda", 15, 7.5)

# ---- provenance ------------------------------------------------------------------------------------------------
md5 = function(f) unname(tools::md5sum(file.path(repo, f)))
write_json(list(script = "scripts/er18_pft_soil_variance.R", run = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                inputs = lapply(inputs, function(f) list(path = f, md5 = md5(f))), sites = nrow(d), sites_rda = nrow(dm), sites_association = nrow(da), pcnm_selected = names(sp),
                R = R.version.string, vegan = as.character(packageVersion("vegan")), ade4 = as.character(packageVersion("ade4")), FactoMineR = as.character(packageVersion("FactoMineR"))),
           file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
