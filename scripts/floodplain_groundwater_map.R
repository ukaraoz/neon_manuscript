### Map of the Meander C groundwater and river sampling locations (2017-2019), in the style of
### scripts/floodplain_sediment_map.R: Esri World Imagery, Web Mercator, scale bars.
### Locations and screen depths: the location files of the three ESS-DIVE groundwater packages (Fox, Anderson, Dewey,
### Keiluweit, Nico): 10.15485/1835881 (2017), 10.15485/1836833 (2018), 10.15485/2550665 (2019).
###   main map: ~1 km around the transect; MOP1-4 piezometers (2017 only) about 250 m to the southeast
###   inset (top right): close-up of the MCB/MCP transect and the river sites, with MCB screen depths and the two
###   sediment coring points (MCB1/MCB3 sediment omics) for reference
### Input:  keiluweit_floodplain_timeseries/data/essdive_groundwater/{2017,2018,2019}_*/..locations.csv
###         floodplain_sediment/metadata/floodplain_sediment_libraries.tsv (sediment coring points)
### Output: floodplain_sediment/figures/floodplain_groundwater_map.{png,pdf}
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
gwd = "/Users/ukaraoz/Work/keiluweit_floodplain_timeseries/data/essdive_groundwater"
out_dir = file.path(repo, "floodplain_sediment/figures")
tile_cache = file.path(repo, "results/sample_map/tile_cache")

# ---- locations ----
rd = function(f, skip = 0) { d = read.csv(f, skip = skip, colClasses = "character", check.names = FALSE)
  names(d)[1:5] = c("id", "depth", "other", "lat", "lon"); d[nzchar(d$id) & d$id != "N/A", ] }
l17 = rd(file.path(gwd, "2017_1835881/2017_MC_MO_locations.csv"))
l18 = rd(file.path(gwd, "2018_1836833/2018_MC locations.csv"), skip = 1)
names(l17)[1:8] = names(l18)[1:8] = c("id", "depth", "other", "lat", "lon", "elev_m", "top", "bottom")
l17 = l17[, 1:8]; l18 = l18[, 1:8]
l19 = rd(file.path(gwd, "2019_2550665/2019_locations.csv")); l19 = l19[grepl("^ER-(MC|MO|PH)", l19$id), ]
pts = unique(rbind(l17[, c("id", "lat", "lon")], l18[, c("id", "lat", "lon")], l19[, c("id", "lat", "lon")]))
pts = pts[!duplicated(pts$id), ]
pts$lat = as.numeric(pts$lat); pts$lon = as.numeric(pts$lon); pts$name = sub("^ER-", "", pts$id)
pts$type = ifelse(grepl("^MCB", pts$name), "MCB well (3 screens)", ifelse(grepl("^MCP", pts$name), "MCP piezometer",
           ifelse(grepl("^MOP", pts$name), "MOP piezometer (2017)", "river")))
scr = unique(rbind(l17, l18)[grepl("^ER-MCB", rbind(l17, l18)$id), c("id", "depth", "top", "bottom")])
scr$s = sprintf("%s %s-%s", substr(scr$depth, 1, 1), scr$top, scr$bottom)
scr_lab = tapply(scr$s, scr$id, function(v) paste(v[order(match(substr(v, 1, 1), c("S", "M", "D")))], collapse = "\n"))
pts$label = pts$name

lib = read.delim(file.path(repo, "floodplain_sediment/metadata/floodplain_sediment_libraries.tsv"), check.names = FALSE,
                 colClasses = "character")
cores = unique(data.frame(name = paste0("MCB", lib$location, " sediment"), lat = as.numeric(lib$latitude), lon = as.numeric(lib$longitude)))

merc = function(lon, lat) data.frame(x = 6378137 * lon * pi / 180, y = 6378137 * log(tan(pi / 4 + lat * pi / 360)))
pts = cbind(pts, merc(pts$lon, pts$lat)); cores = cbind(cores, merc(cores$lon, cores$lat))
k = cos(mean(pts$lat) * pi / 180)
tr = pts[pts$type != "MOP piezometer (2017)", ]
cx = mean(range(tr$x)); cy = mean(range(tr$y))
message(sprintf("%d locations (%s)", nrow(pts), paste(table(pts$type), names(table(pts$type)), collapse = ", ")))

get_esri = function(xr, yr, zoom) tryCatch({
  frame = terra::vect(cbind(rep(xr, each = 2), c(yr, rev(yr))), type = "polygons", crs = "EPSG:3857")
  tl = maptiles::get_tiles(frame, provider = "Esri.WorldImagery", zoom = zoom, crop = TRUE, cachedir = tile_cache)
  df = terra::as.data.frame(tl, xy = TRUE); df$fill = grDevices::rgb(df[[3]], df[[4]], df[[5]], maxColorValue = 255)
  df[, c("x", "y", "fill")]
}, error = function(e) { message("no Esri base map (", conditionMessage(e), ")"); NULL })
scalebar = function(xr, yr, tsize = 2.9, frac = 5, s = 1, left = FALSE) {
  nice = as.vector(outer(c(1, 2, 5), 10^(0:5))); len = max(nice[nice <= diff(xr) * k / frac]); seg = len / 2 / k
  x0 = if (left) xr[1] + 0.06 * s * diff(xr) else xr[2] - 0.06 * s * diff(xr) - 2 * seg; y0 = yr[1] + 0.07 * s * diff(yr); bh = 0.014 * s * diff(yr)
  list(annotate("rect", xmin = x0 - 0.03 * s * diff(xr), xmax = x0 + 2 * seg + 0.05 * s * diff(xr), ymin = y0 - 0.04 * s * diff(yr),
                ymax = y0 + bh + 0.075 * s * diff(yr), fill = "white", alpha = 0.85),
       annotate("rect", xmin = x0 + c(0, seg), xmax = x0 + c(seg, 2 * seg), ymin = y0, ymax = y0 + bh,
                fill = c("black", "white"), colour = "black", linewidth = 0.3),
       annotate("text", x = x0 + c(0, seg, 2 * seg), y = y0 + bh + 0.02 * s * diff(yr), vjust = 0, size = tsize,
                label = c("0", paste(len / 2), paste(len, "m"))))
}
axes = function(xr, yr, n = 3) {
  lonb = pretty(xr / 6378137 * 180 / pi, n); latb = pretty((2 * atan(exp(yr / 6378137)) - pi / 2) * 180 / pi, n)
  dg = function(v) format(v, nsmall = max(0, -floor(log10(diff(range(v)))) + 1), trim = TRUE)
  list(scale_x_continuous(breaks = merc(lonb, 0)$x, labels = paste0(dg(abs(lonb)), "°W"), expand = c(0, 0)),
       scale_y_continuous(breaks = merc(0, latb)$y, labels = paste0(dg(latb), "°N"), expand = c(0, 0)))
}
shapes = c("MCB well (3 screens)" = 21, "MCP piezometer" = 24, "MOP piezometer (2017)" = 22, "river" = 23)
fills = c("MCB well (3 screens)" = "#ff7f2a", "MCP piezometer" = "#f2f2f2", "MOP piezometer (2017)" = "#c77dff", "river" = "#4cc9f0")

# ---- (a) context, ~1 km wide (same frame as the sediment map) ----
half_a = 500 / k
xa = cx + c(-1, 1) * half_a; ya = cy + c(-1, 1) * half_a * 0.75
bm_a = get_esri(xa, ya, 17L)
fw = 45; fh = 28                                   # close-up half-width / half-height (m)
bx = cx + c(-1, 1) * fw / k; by = cy + c(-1, 1) * fh / k
ins_w = 0.455; ins_h = ins_w * (diff(ya) / diff(xa))^-1 * (fh / fw)
ins = c(left = 0.99 - ins_w, bottom = 0.99 - ins_h, right = 0.99, top = 0.99)
ix = xa[1] + diff(xa) * ins[c("left", "right")]; iy = ya[1] + diff(ya) * ins[c("bottom", "top")]
mop = pts[pts$type == "MOP piezometer (2017)", ]
pa = ggplot() +
  (if (!is.null(bm_a)) geom_raster(data = bm_a, aes(x, y, fill = I(fill))) else NULL) +
  annotate("segment", x = c(bx[1], bx[2]), y = c(by[2], by[1]), xend = c(ix[1], ix[2]), yend = c(iy[2], iy[1]),
           colour = "#ffd23f", linewidth = 0.5) +
  annotate("rect", xmin = bx[1], xmax = bx[2], ymin = by[1], ymax = by[2], fill = NA, colour = "#ffd23f", linewidth = 0.8) +
  geom_point(data = mop, aes(x, y), shape = 22, fill = fills[["MOP piezometer (2017)"]], colour = "black", size = 2.2, stroke = 0.5) +
  annotate("label", x = mean(mop$x), y = min(mop$y) - 14 / k, label = "MOP1-4 piezometers (2017)", vjust = 1, size = 2.5,
           fill = "white", alpha = 0.9, linewidth = 0) +
  scalebar(xa, ya, tsize = 2.1, frac = 12, s = 0.45) +
  axes(xa, ya) + coord_fixed(xlim = xa, ylim = ya) +
  labs(x = NULL, y = NULL, title = "Meander C groundwater and river sampling locations, 2017-2019") +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), plot.title = element_text(size = 10, face = "bold"), axis.text = element_text(size = 7))

# ---- (b) close-up of the transect ----
xb = bx; yb = by
bm_b = get_esri(xb, yb, 19L)
tb = pts[pts$type != "MOP piezometer (2017)", ]
# labels: MCB wells above, MCP piezometers below, river sites beside
tb$ly = ifelse(tb$type == "MCB well (3 screens)", tb$y + 5 / k, ifelse(tb$type == "MCP piezometer", tb$y - 4 / k, tb$y))
tb$vj = ifelse(tb$type == "MCB well (3 screens)", 0, ifelse(tb$type == "MCP piezometer", 1, 0.5))
# river sites sit at the frame edges: label them inward
tb$lx = ifelse(tb$type == "river", tb$x + ifelse(tb$name == "PHR5", 2.5, -2.5) / k, tb$x)
tb$hj = ifelse(tb$type == "river", ifelse(tb$name == "PHR5", 0, 1), 0.5)
tb$label[tb$type == "river"] = paste(tb$name[tb$type == "river"], "(river)")
# MCP1 sits next to PHR5: label it above its point so the two labels do not overlap
tb$ly[tb$name == "MCP1"] = tb$y[tb$name == "MCP1"] + 4 / k; tb$vj[tb$name == "MCP1"] = 0
pb = ggplot() +
  (if (!is.null(bm_b)) geom_raster(data = bm_b, aes(x, y, fill = I(fill)), interpolate = TRUE) else NULL) +
  geom_segment(data = tb[tb$type == "MCB well (3 screens)", ], aes(x, y, xend = x, yend = ly), colour = "white", linewidth = 0.35) +
  geom_point(data = cores, aes(x, y), shape = 21, fill = "#ffd23f", colour = "black", size = 2.4, stroke = 0.5) +
  geom_point(data = tb, aes(x, y, shape = type, fill = type), colour = "black", size = 2.6, stroke = 0.5) +
  geom_label(data = tb, aes(lx, ly, label = label, vjust = vj, hjust = hj), size = 2, fill = "white", alpha = 0.9,
             linewidth = 0, lineheight = 0.9, label.padding = unit(1.8, "pt")) +
  scale_shape_manual(values = shapes, guide = "none") + scale_fill_manual(values = fills, guide = "none") +
  scalebar(xb, yb, tsize = 2.2, left = TRUE) +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) + coord_fixed(xlim = xb, ylim = yb) +
  theme_void() + theme(panel.border = element_rect(colour = "#ffd23f", fill = NA, linewidth = 1.6))

# ---- key (bottom left) ----
key = data.frame(type = c(names(shapes), "sediment coring point (MCB1/MCB3 omics)"))
key$y = rev(seq_len(nrow(key))) + 5.3
screens = data.frame(y = rev(seq_len(4)), label = sprintf("%s:  %s cm", sub("^ER-", "", names(scr_lab)), gsub("\n", ",  ", scr_lab)))
pk = ggplot(key, aes(0, y)) +
  geom_point(aes(shape = type, fill = type), colour = "black", size = 2.6, stroke = 0.5) +
  geom_text(aes(0.35, y, label = ifelse(type == "MCB well (3 screens)", "MCB well (3 screens, depths below)", type)),
            hjust = 0, size = 2.5) +
  annotate("text", x = -0.15, y = 5.15, label = "MCB screen depths (S/M/D, cm below ground)", hjust = 0, size = 2.4, fontface = "bold") +
  geom_text(data = screens, aes(-0.15, y, label = label), hjust = 0, size = 2.3, inherit.aes = FALSE) +
  scale_shape_manual(values = c(shapes, "sediment coring point (MCB1/MCB3 omics)" = 21), guide = "none") +
  scale_fill_manual(values = c(fills, "sediment coring point (MCB1/MCB3 omics)" = "#ffd23f"), guide = "none") +
  coord_cartesian(xlim = c(-0.3, 6.2), ylim = c(0.4, nrow(key) + 5.9), expand = FALSE) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = "grey35", linewidth = 0.4),
                       plot.margin = margin(3, 3, 3, 3))

g = pa + inset_element(pb, left = ins[["left"]], bottom = ins[["bottom"]], right = ins[["right"]], top = ins[["top"]],
                       align_to = "panel") +
  inset_element(pk, left = 0.01, bottom = 0.015, right = 0.36, top = 0.33, align_to = "panel")
ggsave(file.path(out_dir, "floodplain_groundwater_map.png"), g, width = 8, height = 6.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "floodplain_groundwater_map.pdf"), g, width = 8, height = 6.6, device = cairo_pdf, bg = "white")
d = function(a, b) { r = pi / 180; x = sin((b$lat - a$lat) * r / 2)^2 + cos(a$lat * r) * cos(b$lat * r) * sin((b$lon - a$lon) * r / 2)^2; 2 * 6371000 * asin(sqrt(x)) }
for (w in c("1", "3")) message(sprintf("sediment core MCB%s to groundwater well MCB%s: %.1f m", w, w,
                                       d(cores[cores$name == paste0("MCB", w, " sediment"), ], pts[pts$name == paste0("MCB", w), ])))
