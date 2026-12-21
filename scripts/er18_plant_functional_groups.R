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
###    leaf water content), for all six together and for the five without d13C (redundancy analysis), the variance explained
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
                n_fixing = ptr$n_fixing[m], common = sub(" \\([A-Z]\\)$", "", veg$display_common_name))
# short plotting names for the 4 tree species
tree_short = c("Picea engelmannii" = "Spruce", "Abies lasiocarpa" = "Fir", "Pinus contorta" = "Pine", "Populus tremuloides" = "Aspen")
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
# Fine PFT + tree species: fine PFT with each tree group split into its species (the 4 tree species are 11-62 sites each)
pl$pft_fine_tree = ifelse(pl$level1 %in% "Tree", pl$species, pl$pft_fine)
res_terms = c("Vegetation type" = "vegetation", "Growth form" = "level1", "PFT" = "pft", "Fine PFT" = "pft_fine",
              "Fine PFT + tree sp." = "pft_fine_tree",
              "Family" = "family", "Genus" = "genus", "Species" = "species")
lf = c(leaf_C = "Leaf_C_weight_percent", leaf_N = "Leaf_N_weight_percent", leaf_CN = "CN", d13C = "d13C",
       LMA = "Leaf_LMA_gm2", LWC = "Leaf_LWC_per")
lf_lab = c(leaf_C = "Leaf C", leaf_N = "Leaf N", leaf_CN = "Leaf C:N", d13C = "Leaf d13C",
           LMA = "Leaf mass per area", LWC = "Leaf water content")
for (k in names(lf)) pl[[k]] = as.numeric(leaf[[lf[[k]]]][match(pl$SampleSiteCode, leaf$SampleSiteCode)])
pl$d15N = as.numeric(leaf$d15N[match(pl$SampleSiteCode, leaf$SampleSiteCode)])
extra_lab = c(d15N = "Leaf d15N")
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
lt = rbind(multi(names(lf), "6 leaf traits (w/o d15N)", "leaf"),
           multi(setdiff(names(lf), "d13C"), "5 leaf traits (w/o d15N, d13C)", "leaf"), explain(lf_lab, lf_lab, "leaf"), explain(extra_lab, extra_lab, "leaf_extra"))
res = lt; res$q = p.adjust(res$p, "BH")
wt(cbind(res[, 1:6], adj_r2 = round(res$adj_r2, 4), p = signif(res$p, 3), q = signif(res$q, 3), cv_r2 = round(res$cv_r2, 4)),
   "variance_explained_by_resolution.tsv")

# ---- figures -------------------------------------------------------------------------------------------------
# figure 01 (left): adjusted R2 per leaf trait and resolution (numbers in %). Top rows: the 6 leaf traits together, and the 5
# without d13C (redundancy analysis); bottom row, below the dashed line: leaf d15N, tested alone and not part of the 6. One text colour; the
# fill scale is kept light enough for it. Significance (q) is in the table. Growth form is left out of
# the figure (kept in the table and figure 03). Dotted vertical lines bracket the PFTs. Cross-validated values are in
# variance_explained_by_resolution.tsv and figure 03.
heat = function(x, drop = "Growth form") {
  x = x[!x$resolution %in% drop, ]; keep = setdiff(names(res_terms), drop)
  first = unique(x$label[x$variable == "all"])
  core = x$variable != "all" & x$set != "leaf_extra"; sp = x[x$resolution == "Species" & core, ]
  extra = unique(x$label[x$set == "leaf_extra"])
  rows = c(first, sp$label[order(-sp$adj_r2)], extra)
  x$label = factor(x$label, rev(rows)); x$resolution = factor(x$resolution, keep)
  ng = tapply(x$groups, x$resolution, max); lab_of = function(r) sprintf("%s (%d)", sub("Vegetation type", "Veg. type", r), ng[r])
  x$col = factor(lab_of(as.character(x$resolution)), lab_of(keep))
  x$txt = ifelse(x$adj_r2 < 0.005, "0", sprintf("%.0f", 100 * x$adj_r2))
  ggplot(x, aes(col, label)) + geom_tile(aes(fill = pmax(adj_r2, 0)), colour = "white", linewidth = 0.6) +
    geom_text(aes(label = txt), colour = ink, size = 2.9) +
    scale_fill_gradient(low = "#f4f7fb", high = "#6b9ee3", labels = scales::percent, name = "Adjusted R2",
                        limits = c(0, max(x$adj_r2)), guide = guide_colourbar(barwidth = unit(0.7, "lines"), barheight = unit(6, "lines"))) +
    geom_hline(yintercept = length(rows) - length(first) + 0.5, colour = ink, linewidth = 0.4) +
    geom_hline(yintercept = length(extra) + 0.5, colour = ink, linewidth = 0.4, linetype = "22") +
    geom_vline(xintercept = match("PFT", keep) + c(-0.5, 2.5), colour = ink, linewidth = 0.3, linetype = "22") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(colour = ink, size = 9, face = "bold", angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(colour = ink, size = 9, face = "bold"),
          panel.grid = element_blank(), legend.position = "right", legend.box.spacing = unit(4, "pt"), legend.justification = "center", legend.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 8),
          aspect.ratio = length(rows) * 0.19 / (length(keep) * 0.36), plot.margin = margin(2, 2, 2, 2))
}
# right panel of figure 01: number of sites in each PFT and fine PFT group, as stacked bars. Every group is labelled:
# inside its segment when it has >= lab_min sites, otherwise outside with a leader line (PFT to the left, fine PFT to
# the right), outside labels spaced at least `gap` sites apart.
dist = do.call(rbind, lapply(c("PFT", "Fine PFT"), function(r) { v = res_terms[[r]]
  if (r == "Fine PFT") { t = table(paste(d$pft_fine, ifelse(d$level1 == "Tree", as.character(d$species), ""), sep = "|"))
    k = do.call(rbind, strsplit(paste0(names(t), " "), "|", fixed = TRUE)); parent = k[, 1]; sp = trimws(k[, 2])
  } else { t = table(droplevels(d[[v]])); parent = names(t); sp = rep("", length(t)) }
  z = data.frame(resolution = sprintf("%s (%d groups)", r, nlevels(droplevels(d[[v]]))), parent = parent, species = sp, sites = as.integer(t))
  z$parent_sites = ave(z$sites, z$parent, FUN = sum); z[order(-z$parent_sites, z$parent, -z$sites), ] }))
dist$n_sp = ave(dist$species != "", dist$resolution, dist$parent, FUN = sum)
dist$species[dist$n_sp < 2] = ""; dist = dist[!duplicated(paste(dist$resolution, dist$parent, dist$species)) | dist$species != "", ]
dist$sites = ifelse(dist$species == "" & dist$n_sp == 1, dist$parent_sites, dist$sites)   # a one-species tree group stays whole
dist$common = unname(tree_short[dist$species])
dist$group = ifelse(dist$species == "", dist$parent, dist$common)
dist$resolution = factor(dist$resolution, unique(dist$resolution))
dist$top = ave(dist$sites, dist$resolution, FUN = cumsum); dist$bottom = dist$top - dist$sites; dist$mid = (dist$top + dist$bottom) / 2
dist$shade = factor(ave(as.integer(factor(paste(dist$resolution, dist$parent), unique(paste(dist$resolution, dist$parent)))),
                        dist$resolution, FUN = function(i) (i - min(i) + 1) %% 2))
dist$x = as.integer(dist$resolution)
# tree groups of fine PFT with more than one species: an outline around the group, its species stacked inside, and a
# bracket on the right naming the group and its species
tree_box = do.call(rbind, lapply(split(dist[dist$species != "", ], dist$parent[dist$species != ""]), function(z)
  data.frame(x = z$x[1], n = sum(z$sites), bottom = min(z$bottom), top = max(z$top),
             lab = sprintf("%s (%d):\n%s", z$parent[1], sum(z$sites), paste(sprintf("%s %d", z$common, z$sites), collapse = "\n")))))
lab_min = 45                                               # segments of at least this many sites hold their label
dist$lab = sprintf("%s (%d)", dist$group, dist$sites)
inside = dist[dist$sites >= lab_min & dist$species == "", ]; inside$lab = sapply(seq_len(nrow(inside)), function(i)
  paste(strwrap(inside$lab[i], 13), collapse = "\n"))
outside = dist[dist$sites < lab_min & dist$species == "", ]; outside$lab = sub("Non-/facultatively mycorrhizal", "Non-/fac. mycorrhizal", outside$lab)
bw = 0.4; gap = 22   # gap: vertical spacing of outside labels, in sites
outside = do.call(rbind, lapply(split(outside, outside$x), function(o) { o = o[order(-o$mid), ]; o$ly = o$mid
  for (i in seq_len(nrow(o))[-1]) o$ly[i] = min(o$ly[i], o$ly[i - 1] - gap); o }))
outside$side = ifelse(outside$x == 1, -1, 1)                   # PFT labels to the left, fine PFT labels to the right
outside$x0 = outside$x + outside$side * bw; outside$x1 = outside$x + outside$side * (bw + 0.12); outside$x2 = outside$x + outside$side * (bw + 0.2)
p_dist = ggplot(dist) +
  geom_rect(aes(xmin = x - bw, xmax = x + bw, ymin = bottom, ymax = top, fill = shade), colour = "white", linewidth = 0.5) +
  geom_rect(data = tree_box, aes(xmin = x - bw, xmax = x + bw, ymin = bottom, ymax = top), fill = NA, colour = ink, linewidth = 0.6) +
  geom_segment(data = tree_box, aes(x = x + bw + 0.06, xend = x + bw + 0.06, y = bottom + 1, yend = top - 1), colour = ink, linewidth = 0.5) +
  geom_segment(data = tree_box, aes(x = x + bw + 0.02, xend = x + bw + 0.06, y = bottom + 1, yend = bottom + 1), colour = ink, linewidth = 0.5) +
  geom_segment(data = tree_box, aes(x = x + bw + 0.02, xend = x + bw + 0.06, y = top - 1, yend = top - 1), colour = ink, linewidth = 0.5) +
  geom_text(data = tree_box, aes(x = x + bw + 0.1, y = (bottom + top) / 2, label = lab), hjust = 0, size = 10 / .pt, fontface = "bold",
            colour = ink, lineheight = 0.9) +
  geom_text(data = inside, aes(x = x, y = mid, label = lab), size = 10 / .pt, fontface = "bold", colour = ink, lineheight = 0.85) +
  geom_segment(data = outside, aes(x = x0, xend = x1, y = mid, yend = ly), colour = ink2, linewidth = 0.3) +
  geom_segment(data = outside, aes(x = x1, xend = x2, y = ly, yend = ly), colour = ink2, linewidth = 0.3) +
  geom_text(data = outside, aes(x = x2 + side * 0.03, y = ly, label = lab, hjust = ifelse(side < 0, 1, 0)), size = 10 / .pt, fontface = "bold", colour = ink) +
  scale_fill_manual(values = c(`1` = "#b4b4b4", `0` = "#dcdcdc"), guide = "none") +
  scale_x_continuous(breaks = 1:2, labels = sub(" \\((\\d+) groups\\)", "\n(\\1)", levels(dist$resolution))) +
  scale_y_continuous(labels = function(b) paste0(round(100 * b / max(dist$top)), "%"), breaks = max(dist$top) * seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(-0.9, 2.45), clip = "off") +
  labs(x = NULL, y = sprintf("Sites (%% of %d)", max(dist$top))) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_text(colour = ink, size = 12, face = "bold", lineheight = 0.85),
        axis.text.y = element_text(colour = ink, size = 11, face = "bold"), axis.title.y = element_text(colour = ink, size = 12, face = "bold"),
        plot.margin = margin(2, 150, 2, 2))
p01 = patchwork::wrap_plots(heat(res), patchwork::plot_spacer(), p_dist, widths = c(1.2, 0.06, 1.35))
save_fig(p01, "01_leaf_traits_by_resolution", 12, 5)

# figure 02: PCA of the 6 leaf traits, sites coloured by PFT with the trees split into their 4 species (9 groups).
# Nine colours cannot all stay apart under colour blindness, so groups are also labelled directly and the marker shape
# shows the growth form (palette checked: every pair distinct under normal vision).
pcs = d[complete.cases(d[, names(lf)]), ]
pc = prcomp(pcs[, names(lf)], scale. = TRUE); ve = summary(pc)$importance[2, 1:2]
grp_levels = c("Spruce", "Fir", "Pine", "Aspen", "EcM shrubs", "AM shrubs", "N-fixing forbs", "AM forbs", "Graminoids")
grp = ifelse(pcs$level1 == "Tree", unname(tree_short[as.character(pcs$species)]), as.character(pcs$pft))
stopifnot(all(grp %in% grp_levels))
sc = data.frame(pc$x[, 1:2], grp = factor(grp, grp_levels), form = factor(pcs$level1, c("Tree", "Shrub", "Forb", "Graminoid")))
ld = data.frame(pc$rotation[, 1:2] * 3.2, var = lf_lab[rownames(pc$rotation)])
cen = aggregate(cbind(PC1, PC2) ~ grp, sc, mean)
cen$lab = as.character(cen$grp)
# each group label is tied to its ellipse: anchor = the ellipse point furthest from the other groups' centres; the label
# is pushed outward from the group centre through that point
ell = ggplot_build(ggplot(sc, aes(PC1, PC2, group = grp)) + stat_ellipse(level = 0.68))$data[[1]]
ell$grp = levels(sc$grp)[ell$group]
anc = do.call(rbind, lapply(split(ell, ell$grp), function(e) { g = e$grp[1]; o = cen[cen$grp != g, ]; c0 = cen[cen$grp == g, ]
  dmin = sapply(seq_len(nrow(e)), function(i) min(sqrt((o$PC1 - e$x[i])^2 + (o$PC2 - e$y[i])^2)))
  i = which.max(dmin); v = c(e$x[i] - c0$PC1, e$y[i] - c0$PC2); v = v / sqrt(sum(v^2))
  data.frame(grp = g, ax = e$x[i], ay = e$y[i], nx = 0.6 * v[1], ny = 0.6 * v[2]) }))
# growth form after each group label: (T)ree, (S)hrub, (F)orb, (G)raminoid
gf_of = tapply(as.character(sc$form), sc$grp, function(x) paste(unique(substr(x, 1, 1)), collapse = "/"))
anc$lab = sprintf("%s (%s)", anc$grp, gf_of[anc$grp])
# group labels (at the group means) and loading labels (at the arrow tips) are repelled together so they never overlap
grp_col = c("Spruce" = "#006d2c", "Fir" = "#74c476", "Pine" = "#8c6d1f", "Aspen" = "#f0a020",
            "EcM shrubs" = "#2166ac", "AM shrubs" = "#9467bd", "N-fixing forbs" = "#d62728", "AM forbs" = "#5ab4e6", "Graminoids" = "#f781bf")
# trait labels: anchored at the arrow tip and pushed outward along the arrow, joined to the tip by a thin line
la = ld
labs_all = data.frame(x = la$PC1, y = la$PC2, lab = la$var, nx = 0.32 * la$PC1 / sqrt(la$PC1^2 + la$PC2^2),
                      ny = 0.32 * la$PC2 / sqrt(la$PC1^2 + la$PC2^2))
p = ggplot(sc, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.4) + geom_vline(xintercept = 0, colour = ink2, linewidth = 0.4) +
  geom_point(aes(colour = grp, shape = form), size = 1.5, alpha = 0.22) +
  stat_ellipse(aes(colour = grp), level = 0.68, linewidth = 1.2) +
  geom_segment(data = ld, aes(0, 0, xend = PC1, yend = PC2), colour = "black", linewidth = 1, arrow = arrow(length = unit(8, "pt"), type = "open")) + 
  ggrepel::geom_label_repel(data = labs_all, aes(x, y, label = lab), nudge_x = labs_all$nx, nudge_y = labs_all$ny, colour = "black",
                            family = "serif", fontface = "italic", size = 4, fill = alpha("white", 0.85), label.size = 0, seed = 1,
                            box.padding = 0.15, point.padding = 0.5, min.segment.length = 0, segment.colour = "black", segment.size = 0.4,
                            max.overlaps = Inf, show.legend = FALSE) +
  geom_point(data = anc, aes(ax, ay, colour = grp), size = 1.8, show.legend = FALSE) +
  ggrepel::geom_label_repel(data = anc, aes(ax, ay, label = lab, colour = grp), nudge_x = anc$nx, nudge_y = anc$ny, size = 3.6,
                            fontface = "bold", fill = alpha("white", 0.9), label.size = 0.3, seed = 2, box.padding = 0.3,
                            point.padding = 0.2, min.segment.length = 0, segment.size = 0.6, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = grp_col, name = NULL) +
  scale_shape_manual(values = c(Tree = 17, Shrub = 15, Forb = 16, Graminoid = 18), name = NULL) +
  labs(x = sprintf("PC1 (%.0f %%)", 100 * ve[1]), y = sprintf("PC2 (%.0f %%)", 100 * ve[2])) +
  guides(colour = "none",
         shape = guide_legend(nrow = 1, override.aes = list(size = 4.5, alpha = 1, colour = ink2))) +
  theme(legend.box = "vertical", legend.text = element_text(size = 14, face = "bold", colour = ink), legend.key.size = unit(1.4, "lines"),
        axis.title = element_text(size = 14, face = "bold", colour = ink), axis.text = element_text(size = 12, face = "bold", colour = ink)) +
  coord_equal()
save_fig(p, "02_leaf_trait_pca_by_pft", 9, 8)

# figure 03: cross-validated R2 per leaf trait at the coarse-to-fine resolutions, including fine PFT + tree species
res3 = c("Vegetation type", "Growth form", "PFT", "Fine PFT", "Fine PFT + tree sp.", "Species")
cmp = res[res$variable != "all" & res$set == "leaf" & res$resolution %in% res3, ]
ng3 = tapply(cmp$groups, cmp$resolution, max)[res3]
cmp$resolution = factor(sprintf("%s (%d)", cmp$resolution, ng3[cmp$resolution]), sprintf("%s (%d)", res3, ng3))
z = cmp[grepl("^PFT", cmp$resolution), ]; cmp$label = factor(cmp$label, z$label[order(z$cv_r2)])
col3 = setNames(c("#9e9e9e", "#8c6d1f", "#f0a020", "#2166ac", "#d62728", "#191919"), levels(cmp$resolution))
p = ggplot(cmp, aes(cv_r2, label, colour = resolution)) +
  geom_vline(xintercept = 0, colour = "#c8c8c8") +
  geom_point(size = 3.2, position = position_dodge(width = 0.75)) +
  scale_colour_manual(values = col3, name = NULL) +
  scale_x_continuous(labels = scales::percent, limits = c(0, 1), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Cross-validated R2 (variance explained at sites not used to fit)", y = NULL) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 4))) +
  theme(panel.grid.major.y = element_line(colour = "#ececec"), panel.grid.minor = element_blank(),
        legend.text = element_text(size = 12, face = "bold", colour = ink),
        axis.title = element_text(size = 13, face = "bold", colour = ink), axis.text = element_text(size = 12, face = "bold", colour = ink))
save_fig(p, "03_crossvalidated_by_resolution", 9, 6)

# ---- provenance ------------------------------------------------------------------------------------------------
md5 = function(f) unname(tools::md5sum(file.path(repo, f)))
write_json(list(script = "scripts/er18_plant_functional_groups.R", run = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                inputs = lapply(inputs, function(f) list(path = f, md5 = md5(f))), min_sites = min_sites,
                sites_with_pft = sum(!is.na(pl$pft)), sites_compared = nrow(d), R = R.version.string,
                vegan = as.character(packageVersion("vegan"))),
           file.path(out_dir, "run.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat("done\n")
