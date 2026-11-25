### Map of the two floodplain-sediment sampling locations (Keiluweit / Fendorf East River time series,
### GOLD Gs0151851 + Gs0141020), in the style of scripts/snodgrass_map.R, Web Mercator, scale bar.
### Base map (BASEMAP environment variable):
###   esri (default): Esri World Imagery tiles (maptiles), zoom 17 for (a) and zoom 19 for (b) (~0.23 m/pixel, the finest
###     Esri has here; zoom 20 returns "Map data not yet available"); the close-up is drawn with bilinear smoothing.
###   usgs: USGS The National Map: (a) USGSImageryOnly basemap; (b) USGS NAIP Plus imagery (the sharpest USGS
### imagery at this site, ~0.6 m; the USGSImageryOnly basemap is ~1 m here). Both requested once via the ArcGIS REST
### export endpoints and cached as PNG in floodplain_sediment/figures/basemap_cache/.
### Optional Google satellite base map (Maps Static API): run with BASEMAP=google and the key in GOOGLE_MAPS_API_KEY
### (e.g. in ~/.Renviron). Output: floodplain_sediment_map.{png,pdf} (esri), floodplain_sediment_map_<usgs|google>.{png,pdf} otherwise. Google's logo and imagery
### attribution are printed inside each image and must stay visible in a published figure.
### Input:  floodplain_sediment/metadata/floodplain_sediment_libraries.tsv
### Output: floodplain_sediment/figures/floodplain_sediment_map.{png,pdf}
###   main map: ~1 km around the sites; inset (top right): close-up of the two coring locations with their library
###   counts, linked to its outline on the main map; inset (bottom left): the sampling-design figure
###   (scripts/plot_floodplain_design.R)
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "floodplain_sediment/figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
usgs = list(
  imagery = "https://basemap.nationalmap.gov/arcgis/rest/services/USGSImageryOnly/MapServer/export",
  naip    = "https://imagery.nationalmap.gov/arcgis/rest/services/USGSNAIPPlus/ImageServer/exportImage")
basemap = Sys.getenv("BASEMAP", "esri")
stopifnot(basemap %in% c("esri", "usgs", "google"))
tile_cache = file.path(repo, "results/sample_map/tile_cache")
if (basemap == "google" && !nzchar(Sys.getenv("GOOGLE_MAPS_API_KEY"))) stop("BASEMAP=google needs GOOGLE_MAPS_API_KEY")
cachedir = file.path(out_dir, "basemap_cache")
dir.create(cachedir, showWarnings = FALSE)

lib = read.delim(file.path(repo, "floodplain_sediment/metadata/floodplain_sediment_libraries.tsv"), check.names = FALSE,
                 colClasses = "character")
stopifnot(nrow(lib) == 108)
loc = do.call(rbind, lapply(split(lib, lib$location), function(z) {
  stopifnot(length(unique(z$latitude)) == 1, length(unique(z$longitude)) == 1)
  data.frame(location = z$location[1], lat = as.numeric(z$latitude[1]), lon = as.numeric(z$longitude[1]), alt = z$`altitude (m)`[1],
             n_mg = sum(z$modality == "MG"), n_mt = sum(z$modality == "MTX"))
}))
merc = function(lon, lat) data.frame(x = 6378137 * lon * pi / 180, y = 6378137 * log(tan(pi / 4 + lat * pi / 360)))
loc = cbind(loc, merc(loc$lon, loc$lat))
hv = function(a1, o1, a2, o2) { r = pi / 180; d = sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2; 2 * 6371000 * asin(sqrt(d)) }
dist_m = hv(loc$lat[1], loc$lon[1], loc$lat[2], loc$lon[2])
k = cos(mean(loc$lat) * pi / 180)        # Web Mercator metres per ground metre = 1/k
cx = mean(loc$x); cy = mean(loc$y)

# USGS image for a Web Mercator frame: one export request of nx x ny pixels, cached as PNG
get_bm = function(xr, yr, service, nx) tryCatch({
  ny = round(nx * diff(yr) / diff(xr))
  f = file.path(cachedir, sprintf("%s_%.0f_%.0f_%.0f_%.0f_%d.png", service, xr[1], yr[1], xr[2], yr[2], nx))
  if (!file.exists(f)) {
    url = paste0(usgs[[service]], "?bbox=", paste(c(xr[1], yr[1], xr[2], yr[2]), collapse = ","),
                 "&bboxSR=3857&imageSR=3857&size=", nx, ",", ny, "&format=png24&f=image")
    utils::download.file(url, f, mode = "wb", quiet = TRUE)
  }
  # a plain PNG has no georeference; terra then reads it with rows bottom-up, so flip before setting the extent
  r = suppressWarnings(terra::rast(f)); r = terra::flip(r, "vertical"); terra::ext(r) = c(xr, yr); terra::crs(r) = "EPSG:3857"
  df = terra::as.data.frame(r, xy = TRUE)
  df$fill = grDevices::rgb(df[[3]], df[[4]], df[[5]], maxColorValue = 255)
  df[, c("x", "y", "fill")]
}, error = function(e) { message("no base map (", conditionMessage(e), ")"); NULL })

# Esri World Imagery tiles for a Web Mercator frame
get_esri = function(xr, yr, zoom) tryCatch({
  frame = terra::vect(cbind(rep(xr, each = 2), c(yr, rev(yr))), type = "polygons", crs = "EPSG:3857")
  tl = maptiles::get_tiles(frame, provider = "Esri.WorldImagery", zoom = zoom, crop = TRUE, cachedir = tile_cache)
  df = terra::as.data.frame(tl, xy = TRUE)
  df$fill = grDevices::rgb(df[[3]], df[[4]], df[[5]], maxColorValue = 255)
  df[, c("x", "y", "fill")]
}, error = function(e) { message("no Esri base map (", conditionMessage(e), ")"); NULL })

# Google Maps Static API: one satellite image centred on the frame. At zoom z one image pixel (scale = 1) is
# 156543.03392 / 2^z Web Mercator metres; size is limited to 640 x 640 (x2 with scale = 2), so z is the largest
# zoom whose 640-pixel image still covers the frame. The returned image is cropped to the frame.
get_google = function(xr, yr) tryCatch({
  res = function(z) 156543.03392 / 2^z
  z = max(Filter(function(z) diff(xr) / res(z) <= 640 && diff(yr) / res(z) <= 640, 0:21))
  w = ceiling(diff(xr) / res(z)) + 2; h = ceiling(diff(yr) / res(z)) + 2
  cx = mean(xr); cy = mean(yr)
  lon = cx / 6378137 * 180 / pi; lat = (2 * atan(exp(cy / 6378137)) - pi / 2) * 180 / pi
  f = file.path(cachedir, sprintf("google_%.6f_%.6f_z%d_%dx%d.png", lat, lon, z, w, h))
  if (!file.exists(f)) {
    url = sprintf("https://maps.googleapis.com/maps/api/staticmap?center=%.7f,%.7f&zoom=%d&size=%dx%d&scale=2&maptype=satellite&format=png&key=%s",
                  lat, lon, z, w, h, Sys.getenv("GOOGLE_MAPS_API_KEY"))
    utils::download.file(url, f, mode = "wb", quiet = TRUE)
  }
  r = suppressWarnings(terra::rast(f)); r = terra::flip(r, "vertical")
  terra::ext(r) = c(cx + c(-1, 1) * w * res(z) / 2, cy + c(-1, 1) * h * res(z) / 2); terra::crs(r) = "EPSG:3857"
  r = terra::crop(r, terra::ext(xr[1], xr[2], yr[1], yr[2]))
  message(sprintf("Google Static Maps: zoom %d, %.2f m/pixel (Web Mercator), %d x %d px", z, res(z) / 2, 2 * w, 2 * h))
  df = terra::as.data.frame(r, xy = TRUE)
  df$fill = grDevices::rgb(df[[3]], df[[4]], df[[5]], maxColorValue = 255)
  df[, c("x", "y", "fill")]
}, error = function(e) { message("no Google base map (", conditionMessage(e), ")"); NULL })

# scale bar: a round length near 1/frac of the map width; s scales the bar height and padding
scalebar = function(xr, yr, tsize = 2.9, frac = 5, s = 1) {
  nice = as.vector(outer(c(1, 2, 5), 10^(0:5))); len = max(nice[nice <= diff(xr) * k / frac]); seg = len / 2 / k
  x0 = xr[2] - 0.06 * s * diff(xr) - 2 * seg; y0 = yr[1] + 0.07 * s * diff(yr); bh = 0.014 * s * diff(yr)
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
theme_map = theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), plot.title = element_text(size = 10, face = "bold"), axis.text = element_text(size = 7))

# ---- (a) context, ~1 km wide ----
half_a = 500 / k
xa = cx + c(-1, 1) * half_a; ya = cy + c(-1, 1) * half_a * 0.75
bm_a = switch(basemap, esri = get_esri(xa, ya, 17L), google = get_google(xa, ya), usgs = get_bm(xa, ya, "imagery", 2000))
# inset position, as fractions of the main panel (top right), and in map coordinates for the zoom lines
# inset width as a fraction of the panel; height follows from the two aspect ratios, so the inset fills its box exactly
# and the zoom lines meet its corners (close-up frame: 70 x 48 m)
ins_w = 0.455; ins_h = ins_w * (diff(ya) / diff(xa))^-1 * (48 / 70)
ins = c(left = 0.99 - ins_w, bottom = 0.99 - ins_h, right = 0.99, top = 0.99)
ix = xa[1] + diff(xa) * ins[c("left", "right")]; iy = ya[1] + diff(ya) * ins[c("bottom", "top")]
bx = cx + c(-1, 1) * 35 / k; by = cy + c(-1, 1) * 24 / k
pa = ggplot() +
  (if (!is.null(bm_a)) geom_raster(data = bm_a, aes(x, y, fill = I(fill))) else NULL) +
  annotate("segment", x = c(bx[1], bx[2]), y = c(by[2], by[1]), xend = c(ix[1], ix[2]), yend = c(iy[2], iy[1]),
           colour = "#ffd23f", linewidth = 0.5) +
  annotate("rect", xmin = bx[1], xmax = bx[2], ymin = by[1], ymax = by[2], fill = NA, colour = "#ffd23f", linewidth = 0.8) +
  scalebar(xa, ya, tsize = 2.1, frac = 12, s = 0.45) +
  axes(xa, ya) + coord_fixed(xlim = xa, ylim = ya) + labs(x = NULL, y = NULL, title = "East River floodplain, Meander C") +
  theme_map

# ---- (b) close-up of the two coring locations ----
half_b = 35 / k
xb = cx + c(-1, 1) * half_b; yb = cy + c(-1, 1) * 24 / k
bm_b = switch(basemap, esri = get_esri(xb, yb, 19L), google = get_google(xb, yb),
              usgs = get_bm(xb, yb, "naip", 700))   # USGS: ~0.1 m output pixels; source ~0.6 m
# location 1/3 in the IMG sample names = MCB1/MCB3 of the OSTI records (inferred from the matching numbers)
loc$label = sprintf("MCB%s\n%d MG, %d MTX", loc$location, loc$n_mg, loc$n_mt)
loc$ly = loc$y + ifelse(loc$location == "1", -1, 1) * 9 / k
pb = ggplot() +
  (if (!is.null(bm_b)) geom_raster(data = bm_b, aes(x, y, fill = I(fill)), interpolate = TRUE) else NULL) +
  annotate("segment", x = loc$x[1], y = loc$y[1], xend = loc$x[2], yend = loc$y[2], colour = "white", linewidth = 0.5,
           linetype = "22") +
  annotate("label", x = cx, y = cy + 2.5 / k, label = sprintf("%.1f m", dist_m), size = 2.4, fill = "white", alpha = 0.9,
           linewidth = 0) +
  geom_segment(data = loc, aes(x, y, xend = x, yend = ly), colour = "white", linewidth = 0.4) +
  geom_point(data = loc, aes(x, y), shape = 21, fill = "#ffd23f", colour = "black", size = 3.2, stroke = 0.7) +
  geom_label(data = loc, aes(x, ly, label = label, vjust = ifelse(location == "1", 1, 0)), size = 2.4, fill = "white",
             alpha = 0.92, linewidth = 0, lineheight = 0.95, label.padding = unit(3, "pt")) +
  scalebar(xb, yb, tsize = 2.3) +
  scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) + coord_fixed(xlim = xb, ylim = yb) +
  theme_void() + theme(panel.border = element_rect(colour = "#ffd23f", fill = NA, linewidth = 1.6))

out_name = if (basemap == "esri") "floodplain_sediment_map" else paste0("floodplain_sediment_map_", basemap)
# sampling-design figure (scripts/plot_floodplain_design.R, run in its own environment; it also re-saves its own files)
# as a second inset at the bottom left, scaled up by design_scale (text and geometry together)
design_scale = 1.2   # inset drawn 1.2x its standalone size (text 6-6.6 pt)
Sys.setenv(DESIGN_SCALE = design_scale, DESIGN_SAVE = "0")
de = new.env(); sys.source(file.path(repo, "scripts/plot_floodplain_design.R"), envir = de)
Sys.unsetenv(c("DESIGN_SCALE", "DESIGN_SAVE"))
pd = de$g + theme(plot.background = element_rect(fill = "white", colour = "grey35", linewidth = 0.4),
                  plot.margin = margin(4, 4, 4, 4))
panel_w = 7.1; panel_h = panel_w * diff(ya) / diff(xa)     # approximate panel size (in) of the 8 x 6.6 in figure
dw = (de$w + 0.12) / panel_w; dh = (de$h + 0.12) / panel_h
g = pa + inset_element(pb, left = ins[["left"]], bottom = ins[["bottom"]], right = ins[["right"]], top = ins[["top"]],
                       align_to = "panel") +
  inset_element(pd, left = 0.01, bottom = 0.015, right = 0.01 + dw, top = 0.015 + dh, align_to = "panel")
ggsave(file.path(out_dir, paste0(out_name, ".png")), g, width = 8, height = 6.6, dpi = 300, bg = "white")
ggsave(file.path(out_dir, paste0(out_name, ".pdf")), g, width = 8, height = 6.6, device = cairo_pdf, bg = "white")
message(sprintf("distance between locations: %.1f m -> %s", dist_m, file.path(out_dir, paste0(out_name, ".png"))))
