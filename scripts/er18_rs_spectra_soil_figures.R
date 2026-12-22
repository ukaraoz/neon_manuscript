### Figures for the airborne remote sensing vs AlphaEarth soil workflow (scripts/er18_rs_spectra_soil.py).
### Input: results/alphaearth/soil_rs/cv_r2.tsv, delta_r2.tsv, residual_variograms.tsv
### Output: results/alphaearth/soil_rs/
###   01_r2_by_set_block, 02_r2_by_set_random (.pdf/.png): out-of-fold R2 of the mean ensemble (average of the six base models), soil variables (rows,
###     grouped by class) x feature sets (columns, grouped by source), in the style of plant_to_soil figure 02;
###     leave-one-block-out; random 10-fold x 3. Not shown (in cv_r2.tsv): Spectra (BN derivative), and AlphaEarth + RS
###     and AlphaEarth + spectra (within ~0.01-0.03 of AlphaEarth + RS + spectra)
###   01b_ccc_by_set_block (.pdf/.png): as 01, with Lin's concordance correlation coefficient (CCC) in place of R2: agreement
###     of the pooled out-of-fold predictions with the observed values (1 = on the 1:1 line, 0 = none); computed from
###     oof_predictions.tsv.gz (scheme "block", mean ensemble), written to cv_ccc_block.tsv
###   03_added_value_block (.pdf/.png): R2 gained by adding one source to another (mean ensemble, leave-one-block-out),
###     with the 95 % block-bootstrap interval; filled = interval above 0
###   04_added_value_models (.pdf/.png): the same gains for the mean ensemble, stacked ensemble, random forest and ridge, side by side
###   05_residual_variograms (.pdf/.png): variograms of the CV residuals of the mean ensemble (residual_variograms.tsv,
###     scripts/er18_variograms.py), rows airborne (RS + spectra), AlphaEarth 2018, both; leave-one-block-out and random
###     CV, each relative to its own variance; soil values in grey (distance classes with < 30 pairs left out). The soil
###     variograms themselves: scripts/er18_soil_variograms_figures.R (results/soil_variance_pca/variograms/)
### Usage: Rscript scripts/er18_rs_spectra_soil_figures.R
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
repo = Sys.getenv("NEON_REPO", "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript")
od = file.path(repo, "results/alphaearth/soil_rs")
cvr = fread(file.path(od, "cv_r2.tsv"), data.table = FALSE)
dl = fread(file.path(od, "delta_r2.tsv"), data.table = FALSE)
ink = "#191919"; ink2 = "#666666"
theme_set(theme_minimal(base_size = 11) + theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
          panel.grid.minor = element_blank()))
save2 = function(p, name, w, h) { ggsave(file.path(od, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(od, paste0(name, ".png")), p, width = w, height = h, dpi = 200, bg = "white") }
soil_class = c("Bulk density" = "Physical", "Water content" = "Physical", "Microbial C" = "Microbial", "Microbial N" = "Microbial",
               "Extractable org. C" = "Extractable C and N", "Total extractable N" = "Extractable C and N", "Nitrate" = "Extractable C and N",
               "Ammonium" = "Extractable C and N", "Dissolved org. N" = "Extractable C and N", "pH" = "Acidity",
               "TOC" = "Organic matter, C and N", "TIC" = "Organic matter, C and N", "Total N" = "Organic matter, C and N")
set_group = c("Lidar terrain" = "Airborne", "Vegetation indices" = "Airborne", "Canopy foliar traits" = "Airborne",
              "RS indices" = "Airborne", "Spectra (reflectance)" = "Airborne", "Spectra (BN derivative)" = "Airborne",
              "RS + spectra" = "Airborne", "AE 2018" = "AlphaEarth", "AE Mean + SD" = "AlphaEarth",
              "AE 2018 + RS" = "AlphaEarth\n+ airborne", "AE 2018 + spectra" = "AlphaEarth\n+ airborne",
              "AE 2018 + RS + spectra" = "AlphaEarth\n+ airborne", "AE Mean + SD + RS" = "AlphaEarth\n+ airborne",
              "AE Mean + SD + spectra" = "AlphaEarth\n+ airborne", "AE Mean + SD + RS + spectra" = "AlphaEarth\n+ airborne")
strip_t = theme(strip.text = element_text(face = "bold", size = 8), strip.placement = "outside",
                panel.spacing = unit(0.5, "lines"))

# 01, 02: style and arrangement of plant_to_soil figure 02 (scripts/er18_plant_to_soil.R): rows = soil variables grouped by
# class (group title with a bar on the left), columns = feature sets grouped by source (line above each group title, below
# the vertical labels); red = R2 above 0 (better than predicting the mean), blue = below 0; legend: colour bar with a
# double-headed arrow and a dash at 0
col_above = "#d6604d"; col_below = "#2166ac"
src_lab = c("Airborne" = "Airborne", "AlphaEarth" = "AlphaEarth", "AlphaEarth\n+ airborne" = "AlphaEarth\n+ airborne")
heat_theme = theme(axis.text.x.bottom = ggtext::element_markdown(colour = ink, size = 11, face = "bold", angle = 90, hjust = 1, vjust = 0.5, lineheight = 1.1),
  axis.text.y = element_text(colour = ink, size = 12, face = "bold"), strip.placement = "outside",
  panel.spacing.y = unit(14, "pt"), panel.spacing.x = unit(14, "pt"), panel.grid = element_blank(),
  strip.text.x.bottom = element_text(colour = ink, size = 12, face = "bold", margin = margin(5, 0, 0, 0)),
  strip.text.y.left = element_text(angle = 0, hjust = 1, colour = ink, size = 12, face = "bold", margin = margin(0, 9, 0, 0)),
  strip.background.x = ggh4x::element_part_rect(side = "t", colour = ink, linewidth = 0.6, fill = NA), strip.clip = "off",
  strip.background.y = ggh4x::element_part_rect(side = "r", colour = ink, linewidth = 0.6, fill = NA),
  strip.switch.pad.grid = unit(4, "pt"), plot.margin = margin(5, 22, 5, 5))
arrow_legend = function(lim, title, lab_top, lab_bottom, labf) {
  lv = data.frame(y = seq(-lim, lim, length.out = 101)); br = pretty(c(0, lim), 3); br = br[br <= lim]; br = sort(unique(c(-br, br)))
  ggplot(lv) + geom_tile(aes(0, y, fill = y), width = 0.5, height = diff(lv$y)[1] * 1.02) +
    scale_fill_gradient2(low = col_below, mid = "#f7f7f7", high = col_above, midpoint = 0, limits = c(-1, 1) * lim, guide = "none") +
    annotate("segment", x = 0.27, xend = 0.36, y = br, yend = br, colour = ink, linewidth = 0.3) +
    annotate("text", x = 0.42, y = br, label = labf(br), hjust = 0, size = 3.4, colour = ink) +
    annotate("segment", x = 1.25, xend = 1.25, y = -lim, yend = lim, colour = ink, linewidth = 0.5,
             arrow = arrow(ends = "both", length = unit(5, "pt"), type = "open")) +
    annotate("segment", x = 1.13, xend = 1.37, y = 0, yend = 0, colour = ink, linewidth = 0.5) +
    annotate("text", x = 1.42, y = lim * 0.85, label = lab_top, hjust = 0, vjust = 1, size = 3.4, colour = ink, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = 1.42, y = -lim * 0.85, label = lab_bottom, hjust = 0, vjust = 0, size = 3.4, colour = ink, fontface = "bold", lineheight = 0.9) +
    annotate("text", x = -0.25, y = lim * 1.12, label = title, hjust = 0, vjust = 0, size = 12 / .pt, fontface = "bold", colour = ink, lineheight = 0.9) +
    coord_cartesian(xlim = c(-0.3, 3.2), ylim = c(-lim * 1.05, lim * 1.35), expand = FALSE, clip = "off") + theme_void()
}
with_legend = function(p, l, lw = 0.3) patchwork::wrap_plots(p, patchwork::wrap_plots(patchwork::plot_spacer(), l, patchwork::plot_spacer(),
                                                                            heights = c(0.3, 1.9, 0.6)), widths = c(1, lw))
# column labels: what the vegetation indices, canopy foliar traits and RS indices are
set_lab = setNames(names(set_group), names(set_group))
small = function(x) sprintf("<br><span style='font-size:8.5pt'>%s</span>", x)          # contents, in a smaller font
set_lab["Vegetation indices"] = paste0("Vegetation indices", small("(NDVI, red-edge NDVI, NDWI, NDNI)"))
set_lab["Canopy foliar traits"] = paste0("Canopy foliar traits", small("(C, N, C:N, LMA, LWC)"))
set_lab["RS indices"] = paste0("RS indices", small("(lidar + vegetation + canopy)"))
LIM = 0.5                                                         # colour clipped to -0.5, 0.5
fig_r2 = function(cvk, name, lab, d = cvr, metric = "R2", lab_top = "Better than\nthe mean", lab_bottom = "Worse than\nthe mean") {
  # not shown (all in cv_r2.tsv): the derivative spectra, and the AlphaEarth + RS and AlphaEarth + spectra sets, which are
  # within ~0.01-0.03 R2 of AlphaEarth + RS + spectra (the "all airborne" set of the added-value figures)
  f = d[d$cv == cvk & d$model == "ens_mean" & !d$set %in% c("Spectra (BN derivative)", "AE 2018 + RS", "AE 2018 + spectra",
                                                                  "AE Mean + SD + RS", "AE Mean + SD + spectra"), ]
  f$col = factor(set_lab[f$set], set_lab[names(set_group)]); f$src = factor(src_lab[set_group[as.character(f$set)]], unique(src_lab))
  f$class = factor(soil_class[f$variable], unique(soil_class))
  ord = names(sort(tapply(f$r2, f$variable, max), decreasing = TRUE))   # within a soil group: best predicted first
  f$row = factor(f$variable, rev(ord))
  f$val = pmin(pmax(f$r2, -LIM), LIM); f$txt = sub("^(-?)0\\.", "\\1.", sprintf("%.2f", f$r2))
  p = ggplot(f, aes(col, row)) + geom_tile(aes(fill = val), colour = "white", linewidth = 0.6) +
    geom_text(aes(label = txt), colour = ink, size = 3) +
    scale_fill_gradient2(low = col_below, mid = "#f7f7f7", high = col_above, midpoint = 0, limits = c(-1, 1) * LIM, guide = "none") +
    facet_grid(class ~ src, scales = "free", space = "free", switch = "both") + coord_cartesian(expand = FALSE) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) + heat_theme
  p = with_legend(p, arrow_legend(LIM, paste0(metric, "\n", lab), lab_top, lab_bottom,
                                  function(b) ifelse(b == 0, "0", ifelse(abs(b) == LIM, sprintf("%s%.1f", ifelse(b > 0, "\u2265 ", "\u2264 -"), abs(b)), sprintf("%.1f", b)))), lw = 0.36)
  ggsave(file.path(od, paste0(name, ".pdf")), p, width = 11, height = 9.6, device = cairo_pdf)
  ggsave(file.path(od, paste0(name, ".png")), p, width = 11, height = 9.6, dpi = 200, bg = "white")
}
fig_r2("block", "01_r2_by_set_block", "(mean ensemble;\nleave-one-block-out\nCV)")
fig_r2("random", "02_r2_by_set_random", "(mean ensemble;\nrandom 10-fold\nCV x 3)")
# 01b: Lin's CCC of the pooled leave-one-block-out predictions (same pooling as the R2 in cv_r2.tsv, which it reproduces)
oof = fread(file.path(od, "oof_predictions.tsv.gz"), data.table = FALSE)
oof = oof[oof$scheme == "block" & !is.na(oof$observed), ]
ccc = function(y, p) 2 * cov(y, p) / (var(y) + var(p) + (mean(y) - mean(p))^2)
cc = do.call(rbind, lapply(split(oof, list(oof$var, oof$set), drop = TRUE), function(x)
  data.frame(var = x$var[1], set = x$set[1], model = "ens_mean", cv = "block", n = nrow(x), ccc = ccc(x$observed, x$ens_mean))))
cc$variable = cvr$variable[match(cc$var, cvr$var)]
fwrite(cc[order(cc$var, cc$set), c("var", "variable", "set", "model", "cv", "n", "ccc")], file.path(od, "cv_ccc_block.tsv"), sep = "\t")
cc$r2 = cc$ccc                                                     # fig_r2 plots the r2 column
fig_r2("block", "01b_ccc_by_set_block", "(mean ensemble;\nleave-one-block-out\nCV)", d = cc, metric = "CCC",
       lab_top = "Agreement with\nthe observed", lab_bottom = "Disagreement")

comp_order = unique(dl$comparison)
fig_delta = function(d, name, w, h, col_by_model = FALSE) {
  d$class = factor(soil_class[d$variable], unique(soil_class)); d$variable = factor(d$variable, names(soil_class))
  d$comparison = factor(d$comparison, rev(comp_order)); d$sig = d$lo95 > 0
  d$model = factor(d$model, c("ens_mean", "stack", "rf", "ridge"), c("Mean ensemble", "Stacked", "Random forest", "Ridge"))
  pd = if (col_by_model) position_dodge(width = 0.8) else position_identity()
  p = ggplot(d, aes(delta, comparison, colour = if (col_by_model) model else NULL)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.45, position = pd,
                   colour = if (col_by_model) NULL else ink2) +
    geom_point(aes(shape = sig), size = 1.6, position = pd, fill = if (col_by_model) NA else ink, stroke = 0.6) +
    scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c("interval includes 0", "interval above 0"), name = NULL) +
    ggh4x::facet_nested(~ class + variable, nest_line = element_line(colour = ink2, linewidth = 0.4)) +
    scale_x_continuous(breaks = c(0, 0.2, 0.4)) + coord_cartesian(xlim = c(-0.15, 0.55)) +
    labs(x = "R2 gained (full set minus base set), leave-one-block-out, with 95% block-bootstrap interval", y = NULL) +
    theme(panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4), axis.text.x = element_text(size = 6),
          axis.text.y = element_text(size = 8), legend.position = "bottom") + strip_t
  if (col_by_model) p = p + scale_colour_manual(values = c("Mean ensemble" = ink, "Stacked" = "#999999", "Random forest" = "#0072B2", "Ridge" = "#D55E00"), name = NULL)
  save2(p, name, w, h)
}
fig_delta(dl[dl$cv == "block" & dl$model == "ens_mean", ], "03_added_value_block", 18, 5.5)
fig_delta(dl[dl$cv == "block", ], "04_added_value_models", 18, 7.5, col_by_model = TRUE)
# ---- 05: residual variograms (scripts/er18_variograms.py) ------------------------------------------------------------------
vg_y = "Dissimilarity\n(relative semivariance)\n\u2190 more similar   less similar \u2192"
cl = as.character(soil_class); gap = unit(ifelse(head(cl, -1) != cl[-1], 1.6, 0.35), "lines")
vgt = theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
            axis.line.y = element_line(colour = ink, linewidth = 0.5), axis.title = element_text(face = "bold", size = 11),
            strip.text = element_text(face = "bold", size = 8), panel.spacing.x = gap, panel.spacing.y = unit(0.8, "lines"),
            panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
            panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3), legend.position = "right")
prep = function(d) { d$mid = sqrt(d$lower_m * d$upper_m); d$class = factor(soil_class[d$variable], unique(soil_class))
  d$variable = factor(d$variable, names(soil_class)); if ("grouping" %in% names(d)) d$grouping = factor(d$grouping, c("Vegetation type", "PFT")); d }
sv = prep(fread(file.path(od, "residual_variograms.tsv"), data.table = FALSE))
lo = sort(unique(sv$lower_m)); hi = sort(unique(sv$upper_m))
u = function(m) ifelse(m >= 1000, " km", " m"); v = function(m) ifelse(m >= 1000, m / 1000, m)
vg_lab = data.frame(mid = sqrt(lo * hi), lab = ifelse(u(lo) == u(hi), paste0(v(lo), "-", v(hi), u(hi)), paste0(v(lo), u(lo), "-", v(hi), u(hi))))
sc_x = scale_x_log10(breaks = vg_lab$mid, labels = vg_lab$lab, minor_breaks = NULL)
row_facets = ggh4x::facet_nested(~ class + variable, nest_line = element_line(colour = ink2, linewidth = 0.4))
rset = c("RS + spectra" = "Airborne\n(RS + spectra)", "AE 2018" = "AlphaEarth 2018", "AE 2018 + RS + spectra" = "AlphaEarth 2018\n+ airborne")
rv = fread(file.path(od, "residual_variograms.tsv"), data.table = FALSE)
rv = prep(rv[rv$set %in% names(rset) & rv$pairs >= 30, ]); rv$set = factor(rset[rv$set], rset)
rv_col = c("Values" = "grey60", "CV residuals (block)" = "#0072B2", "CV residuals (random)" = "#D55E00")
rv_lab = c("Values" = "Soil values", "CV residuals (block)" = "CV residuals (leave-one-block-out)",
           "CV residuals (random)" = "CV residuals (random 10-fold)")
rv$curve = factor(rv$curve, names(rv_col))
p8 = ggplot(rv, aes(mid, relative, colour = curve)) + geom_hline(yintercept = 1, colour = "grey75", linetype = 2) +
  geom_line(aes(linewidth = curve)) + geom_point(size = 0.9) +
  ggh4x::facet_nested(set ~ class + variable, nest_line = element_line(colour = ink2, linewidth = 0.4)) + sc_x +
  scale_y_continuous(limits = c(0, NA)) + scale_colour_manual(values = rv_col, labels = rv_lab, name = NULL) +
  scale_linewidth_manual(values = c(1.3, 0.6, 0.6), guide = "none") +
  labs(x = "Distance between two sites", y = vg_y) + vgt
ggsave(file.path(od, "05_residual_variograms.pdf"), p8, width = 18, height = 9, device = cairo_pdf)
ggsave(file.path(od, "05_residual_variograms.png"), p8, width = 18, height = 9, dpi = 200, bg = "white")
cat("done:", od, "\n")
