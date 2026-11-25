### Sampling-design figure for the floodplain-sediment libraries, sized for print: small cells (0.2 in) with all text at
### >= 5 pt at final size.
###   left, a light-grey depth column (0-90 cm, spanning the matrix height) with the sampled depth intervals in grey
###     (2017 per-core range, 2018-19 fixed intervals), "depth (cm)" and surface/deep labels;
###   right, a bordered matrix of square cells: rows surface MCB1, surface MCB3, deep MCB1, deep MCB3; columns = sampling
###     dates, headed by year, month and a flooded (filled blue drop) / drained (open brown drop) icon. Each cell is
###     one triplicate: MG (metagenomes only) or MG + MTX (metagenomes and metatranscriptomes).
###   legend top left; "plot" and MCB1/MCB3 row labels on the right.
### Locations 1/3 of the IMG sample names are shown as MCB1/MCB3 (OSTI site names; the mapping is inferred).
### Input:  floodplain_sediment/metadata/floodplain_sediment_libraries.tsv
### Output: floodplain_sediment/figures/floodplain_design.{png,pdf}
suppressPackageStartupMessages({ library(ggplot2) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "floodplain_sediment/figures")
lib = read.delim(file.path(repo, "floodplain_sediment/metadata/floodplain_sediment_libraries.tsv"), check.names = FALSE,
                 colClasses = "character")
stopifnot(nrow(lib) == 108)

col = c(ink = "#1c2422", muted = "#5a6662", border = "#7d8884", mg = "#f4cfc9", mgmtx = "#a8322a", flood = "#2a6fc4",
        drain = "#a35f17", band = "#8f9894", soil = "#f2f4f3", line = "#c9d1cd")

sc = as.numeric(Sys.getenv("DESIGN_SCALE", "1"))   # overall scale (used when embedded as an inset in the map)
u = 0.2 * sc                              # inches per cell
pt = function(p) p / ggplot2::.pt         # text size given in points at final size
lw = function(x) x * u / 0.3              # line widths scaled with the cells
fs = 5 * sc                               # base font size (pt)

# ---- cells (one cell = 1 x 1 unit, square with coord_fixed); y grows downwards ----
cm = function(d) d / 22.5                 # depth (cm) -> y: 0-90 cm over the 4 cell rows
rows = data.frame(layer = c("surface", "surface", "deep", "deep"), location = c("1", "3", "1", "3"), y0 = 0:3, y1 = 1:4)
dates = sort(unique(lib$sampling_date)); years = substr(dates, 1, 4)
xpos = seq_along(dates) - 0.5; xmax = length(dates)
cells = merge(expand.grid(date = dates, i = 1:4, stringsAsFactors = FALSE), cbind(i = 1:4, rows))
cells$x = xpos[match(cells$date, dates)]
n_of = function(m) mapply(function(d, l, z) sum(lib$sampling_date == d & lib$location == l & lib$depth_layer == z & lib$modality == m),
                          cells$date, cells$location, cells$layer)
cells$n_mg = n_of("MG"); cells$n_mt = n_of("MTX")
stopifnot(nrow(cells) == 24, all(cells$n_mg == 3), all(cells$n_mt %in% c(0, 3)), sum(cells$n_mg) == 72, sum(cells$n_mt) == 36)
cells$data = ifelse(cells$n_mt > 0, "MG + MTX", "MG")
cond = lib$`flooded/drained`[match(dates, lib$sampling_date)]

# ---- depth column ----
sx = c(-1.25, -0.25)
bands = data.frame(xmin = c(-1.15, -1.15, -0.67, -0.67), xmax = c(-0.83, -0.83, -0.35, -0.35),
                   ymin = cm(c(15, 50, 30, 70)), ymax = cm(c(40, 88, 40, 80)))
ticks = seq(0, 80, 20)

# ---- headers ----
yr = data.frame(year = unique(years), x = tapply(xpos, years, mean)[unique(years)],
                x0 = tapply(xpos, years, min)[unique(years)] - 0.42, x1 = tapply(xpos, years, max)[unique(years)] + 0.42)
drop = function(xc, yc, r) { t = seq(0, 2 * pi, length.out = 61)
  data.frame(x = xc + 1.15 * r * sin(t) * sin(t / 2), y = yc - r * cos(t) - 0.02) }
icons = do.call(rbind, lapply(seq_along(dates), function(i) cbind(drop(xpos[i], -0.33, 0.17), id = i, cond = cond[i])))

y_top = -2.48; y_bot = cm(90) + 0.03; x_left = -3.3; x_right = xmax + 1.2
kx = x_left + 0.04; ky = c(-2.25, -1.85, -1.33, -0.93)   # legend (top left, above the depth labels) anchor and rows

g = ggplot() +
  # depth column
  annotate("rect", xmin = sx[1], xmax = sx[2], ymin = cm(0), ymax = cm(90), fill = col[["soil"]]) +
  annotate("segment", x = sx[1] - 0.05, xend = sx[2] + 0.05, y = 0, yend = 0, colour = col[["ink"]], linewidth = lw(0.5)) +
  geom_rect(data = bands, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = col[["band"]]) +
  annotate("text", x = c(-0.99, -0.51), y = -0.1, label = c("2017", "2018-19"), angle = 90, hjust = 0, size = pt(fs),
           colour = col[["muted"]]) +
  annotate("segment", x = sx[1], xend = sx[1] - 0.08, y = cm(ticks), yend = cm(ticks), colour = col[["muted"]],
           linewidth = lw(0.3)) +
  annotate("text", x = sx[1] - 0.13, y = cm(ticks), label = ticks, hjust = 1, size = pt(fs), colour = col[["muted"]]) +
  annotate("text", x = sx[1] - 1.0, y = 2, label = "depth (cm)", angle = 90, size = pt(fs), colour = col[["muted"]]) +
  annotate("text", x = sx[1] - 1.55, y = c(1, 3), label = c("surface", "deep"), angle = 90, size = pt(fs), fontface = "bold",
           colour = col[["ink"]]) +
  # matrix
  geom_rect(data = cells, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = y0, ymax = y1, fill = data), colour = col[["border"]],
            linewidth = lw(0.25)) +
  annotate("rect", xmin = 0, xmax = xmax, ymin = 0, ymax = 4, fill = NA, colour = col[["ink"]], linewidth = lw(0.45)) +
  annotate("segment", x = 0, xend = xmax, y = 2, yend = 2, colour = col[["ink"]], linewidth = lw(0.45)) +
  annotate("segment", x = c(2, 4), xend = c(2, 4), y = -1.9, yend = 4, colour = col[["ink"]], linewidth = lw(0.3)) +
  annotate("segment", x = c(1, 3, 5), xend = c(1, 3, 5), y = -1.15, yend = 4, colour = col[["ink"]], linewidth = lw(0.15)) +
  # headers: year, month/day, icon
  geom_text(data = yr, aes(x, -1.55, label = year), size = pt(fs + 0.5), fontface = "bold", colour = col[["ink"]]) +
  geom_segment(data = yr, aes(x = x0, xend = x1, y = -1.27, yend = -1.27), colour = col[["line"]], linewidth = lw(0.4)) +
  annotate("text", x = xpos, y = -0.85, label = format(as.Date(dates), "%b"), size = pt(fs),
           colour = col[["ink"]]) +
  geom_polygon(data = icons[icons$cond == "flooded", ], aes(x, y, group = id), fill = col[["flood"]], colour = col[["flood"]],
               linewidth = lw(0.35)) +
  geom_polygon(data = icons[icons$cond == "drained", ], aes(x, y, group = id), fill = "white", colour = col[["drain"]],
               linewidth = lw(0.45)) +
  # row labels
  annotate("text", x = xmax + 0.12, y = -0.33, label = "plot", hjust = 0, size = pt(fs), fontface = "bold", colour = col[["ink"]]) +
  annotate("text", x = xmax + 0.12, y = (rows$y0 + rows$y1) / 2, label = paste0("MCB", rows$location), hjust = 0, size = pt(fs),
           colour = col[["ink"]]) +
  # legend (top left, above the depth labels), one column: data types, a gap, then flooded/drained
  annotate("rect", xmin = kx, xmax = kx + 0.3, ymin = ky[1:2] - 0.15, ymax = ky[1:2] + 0.15, fill = c(col[["mg"]], col[["mgmtx"]]),
           colour = col[["border"]], linewidth = lw(0.2)) +
  geom_polygon(data = drop(kx + 0.15, ky[3], 0.15), aes(x, y), fill = col[["flood"]], colour = col[["flood"]], linewidth = lw(0.3)) +
  geom_polygon(data = drop(kx + 0.15, ky[4], 0.15), aes(x, y), fill = "white", colour = col[["drain"]], linewidth = lw(0.4)) +
  annotate("text", x = kx + 0.42, y = ky, hjust = 0, size = pt(fs), colour = col[["ink"]],
           label = c("MG", "MG + MTX", "flooded", "drained")) +
  scale_fill_manual(values = c(MG = col[["mg"]], `MG + MTX` = col[["mgmtx"]]), guide = "none") +
  scale_y_reverse(limits = c(y_bot, y_top), expand = c(0, 0)) +
  scale_x_continuous(limits = c(x_left, x_right), expand = c(0, 0)) +
  coord_fixed(ratio = 1) +
  theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(0, 0, 0, 0))

w = u * (x_right - x_left); h = u * (y_bot - y_top)
if (Sys.getenv("DESIGN_SAVE", "1") == "1") {
  ggsave(file.path(out_dir, "floodplain_design.png"), g, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(out_dir, "floodplain_design.pdf"), g, width = w, height = h, device = cairo_pdf, bg = "white")
}
message(sprintf("figure %.2f x %.2f in; text %g-%g pt", w, h, fs, fs + 0.5))
