### Map of the Snodgrass sampling area: NEON (2018) and drought project (2023) metagenome samples, over terrain slope
### Adapted from /Users/ukaraoz/Work/amplicon-seq-workflow/scripts/sample-map.R (v1.9, --colour=family --trees=species
### --slope): Esri World Imagery base map (maptiles), USGS 3DEP slope and contours, Web Mercator, scale bar.
### Input:  data/fastq2metadata.tsv (sample metadata), results/sample_map/location2cluster.tsv (location -> cluster;
###         the Snodgrass area is cluster C21 of scripts/sample_location_clusters.R),
###         NEON plant table: amplicon-seq-workflow/config/neon_er_ER18_ER22/metadata/NEON_LeafTraits_master_11.28.2023.csv
###         (Family, PlantGenusSpecies per NEON sampling code NNN-ER18)
### Output: results/sample_map/snodgrass_map.{png,pdf}
###         results/sample_map/snodgrass_samples.tsv: one row per sample: project, site/vegetation, plant family and
###           species (NEON), date, depth, coordinates, distance to the nearest sample of the other project
###         results/sample_map/dem_snodgrass_3dep.tif: the 3DEP elevation used for slope (downloaded once, then reused)
### Points: NEON locations: fill = plant family within the vegetation type (Meadow greens, Shrubs oranges, most common
###   family darkest; litter grey), Trees by species (lodgepole pine and Engelmann spruce: conifer, darker; aspen:
###   broadleaf, lightest); shape = vegetation type. Drought plots: white diamonds, one label per drought site.
### Slope: from the USGS 3DEP 1 m-class elevation service, computed in UTM 13N, in 10-degree classes, semi-transparent,
###   with 10 m contour lines.
suppressPackageStartupMessages({ library(ggplot2) })

repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(repo, "results/sample_map")
plant_file = "/Users/ukaraoz/Work/amplicon-seq-workflow/config/neon_er_ER18_ER22/metadata/NEON_LeafTraits_master_11.28.2023.csv"
provider = "Esri.WorldImagery"
cachedir = file.path(out_dir, "tile_cache")
dem_file = file.path(out_dir, "dem_snodgrass_3dep.tif")
contour_m = 10

# ---- samples of the Snodgrass cluster ----
m = read.delim(file.path(repo, "data/fastq2metadata.tsv"), check.names = FALSE, quote = "", colClasses = "character")
l2c = read.delim(file.path(out_dir, "location2cluster.tsv"), check.names = FALSE)
m = m[m$use %in% "TRUE" & !m$latitude %in% c("", "NA"), ]
m$lat = as.numeric(m$latitude); m$lon = as.numeric(m$longitude)
m$cluster = l2c$cluster[match(paste(round(m$lat, 4), round(m$lon, 4)), paste(l2c$lat_r, l2c$lon_r))]
s = m[m$cluster %in% "C21", ]
s = s[!duplicated(s$sample), ]
s$project_label = ifelse(grepl("drought", s$project), "drought project (2023)", ifelse(grepl("neon", s$project), "NEON (2018)", s$project))
stopifnot(nrow(s) == 63, setequal(unique(s$project_label), c("drought project (2023)", "NEON (2018)")))
neon = s$project_label == "NEON (2018)"
s$vegetation = ifelse(neon, s[["Vegetation Type"]], s$drought_vegetation)

# plant family and species of the NEON locations
pl = read.csv(plant_file, check.names = FALSE, colClasses = "character")
s$code = sub("-SC-SDNA$", "", s$sample)
s$family = ifelse(neon, pl$Family[match(s$code, pl$SampleSiteCode)], NA)
s$species = ifelse(neon, pl$PlantGenusSpecies[match(s$code, pl$SampleSiteCode)], NA)
s$family[s$family %in% ""] = NA
stopifnot(!anyNA(s$species[neon]), !anyNA(s$vegetation))

# plant classes (NEON): family shades within the vegetation hue; Trees by species
ramps = list(Meadow = c("#00441b", "#2b9348", "#80c95b", "#d9f0a3"), Shrubs = c("#7f2704", "#d94801", "#fdae6b"))
tree_sp = list(Pinus = c("lodgepole pine", "conifer", "#3f007d"), Picea = c("Engelmann spruce", "conifer", "#7b6bc4"),
               Abies = c("fir", "conifer", "#5b3a9e"), Populus = c("aspen", "broadleaf", "#cbc0f0"))
s$plant_class = NA_character_; class_cols = c()
for (vt in c("Meadow", "Shrubs")) {
  sel = neon & s$vegetation == vt
  cnt = table(s$family[sel & !is.na(s$family)]); cnt = cnt[order(-cnt, names(cnt))]
  stopifnot(length(cnt) <= length(ramps[[vt]]))
  sp_of = sapply(names(cnt), function(f) paste(sort(unique(s$species[sel & s$family %in% f])), collapse = ", "))
  lv = paste0(vt, ": ", names(cnt), " (", sp_of, ")")
  s$plant_class[sel & !is.na(s$family)] = lv[match(s$family[sel & !is.na(s$family)], names(cnt))]
  class_cols = c(class_cols, setNames(ramps[[vt]][seq_along(lv)], lv))
  if (any(sel & is.na(s$family))) { s$plant_class[sel & is.na(s$family)] = paste0(vt, ": no plant (litter)")
    class_cols[paste0(vt, ": no plant (litter)")] = "#8c8c8c" }
}
sel = neon & s$vegetation == "Trees"; genus = sub(" .*", "", s$species[sel])
stopifnot(all(genus %in% names(tree_sp)))
tlab = sapply(genus, function(g) paste0("Trees: ", tree_sp[[g]][1], " (", tree_sp[[g]][2], ")"))
s$plant_class[sel] = tlab
for (g in intersect(names(tree_sp), unique(genus))) class_cols[paste0("Trees: ", tree_sp[[g]][1], " (", tree_sp[[g]][2], ")")] = tree_sp[[g]][3]
stopifnot(!anyNA(s$plant_class[neon]))

# distance to the nearest sample of the other project (great circle, m)
hv = function(a1, o1, a2, o2) { r = pi / 180; d = sin((a2 - a1) * r / 2)^2 + cos(a1 * r) * cos(a2 * r) * sin((o2 - o1) * r / 2)^2; 2 * 6371000 * asin(sqrt(d)) }
s$nearest_other_project_m = sapply(seq_len(nrow(s)), function(i) {
  o = s$project_label != s$project_label[i]; round(min(hv(s$lat[i], s$lon[i], s$lat[o], s$lon[o]))) })
tab = s[order(s$project_label, s$nearest_other_project_m, s$sample),
        c("sample", "project", "project_label", "Site Name", "drought_site", "drought_replicate", "drought_timepoint", "vegetation",
          "family", "species", "sampling_date", "depth (cm)", "lat", "lon", "nearest_other_project_m")]
names(tab) = c("sample", "project", "project_label", "site_name", "drought_site", "drought_replicate", "drought_timepoint", "vegetation",
               "plant_family", "plant_species", "sampling_date", "depth_cm", "latitude", "longitude", "nearest_other_project_m")
write.table(tab, file.path(out_dir, "snodgrass_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# ---- locations, in Web Mercator ----
merc = function(lon, lat) data.frame(x = 6378137 * lon * pi / 180, y = 6378137 * log(tan(pi / 4 + lat * pi / 360)))
s = cbind(s, merc(s$lon, s$lat))
# drought plots: repeated samples of a plot differ in the 7th decimal; one location per plot
s$loc_key = ifelse(neon, s$sample, paste("D", s$drought_site, s$drought_replicate))
loc = do.call(rbind, lapply(split(s, s$loc_key), function(z) data.frame(
  x = mean(z$x), y = mean(z$y), project = z$project_label[1], vegetation = z$vegetation[1], plant_class = z$plant_class[1],
  n = nrow(z), code = if (z$project_label[1] == "NEON (2018)") sub("-.*", "", z$sample[1]) else NA_character_,
  drought_site = z$drought_site[1])))
nl = loc[loc$project == "NEON (2018)", ]; dl = loc[loc$project != "NEON (2018)", ]
dsites = do.call(rbind, lapply(split(dl, dl$drought_site), function(z)
  data.frame(x = mean(z$x), y = mean(z$y), text = sprintf("drought site %s\n%s\n%d plots, %d samples", z$drought_site[1],
                                                           paste(strwrap(z$vegetation[1], width = 16), collapse = "\n"), nrow(z), sum(z$n)))))
dsites = dsites[order(dsites$x), ]

pad = function(r, f) { w = max(diff(r), 200); mean(r) + c(-1, 1) * w * (0.5 + f) }
xr = pad(range(s$x), 0.10); yr = pad(range(s$y), 0.10)
if (diff(yr) < 0.5 * diff(xr)) yr = mean(yr) + c(-1, 1) * 0.25 * diff(xr)
if (diff(xr) < 0.5 * diff(yr)) xr = mean(xr) + c(-1, 1) * 0.25 * diff(yr)
zoom = min(18L, as.integer(floor(log2(2700 * 156543.03 / diff(xr)))))
# drought-site labels placed so that no leader line crosses another or passes over another site's plots:
# all labels in a row below the plots: westernmost site a little to the west of its plots, middle site straight below,
# eastern site(s) below and to the east
nd = nrow(dsites); below = min(dsites$y) - 0.05 * diff(yr)
dsites$lx = dsites$x; dsites$ly = below; dsites$vj = 1
dsites$lx[1] = dsites$x[1] - 0.025 * diff(xr)
# eastern site(s): just clear of the middle label, so the leader line stays above it (label half width ~0.055 of the map)
if (nd >= 3) for (i in 3:nd) dsites$lx[i] = max(dsites$x[i] + 0.04 * diff(xr), dsites$lx[i - 1] + 0.125 * diff(xr))
yr[1] = min(yr[1], below - 0.21 * diff(yr))   # room below the drought plots for the (up to four-line) labels
frame = terra::vect(cbind(rep(xr + c(-1, 1) * 0.05 * diff(xr), each = 2), c(yr + c(-1, 1) * 0.05 * diff(yr), rev(yr + c(-1, 1) * 0.05 * diff(yr)))),
                    type = "polygons", crs = "EPSG:3857")   # frame with a margin, so tiles and DEM cover it

# ---- base map ----
bm = tryCatch({
  tl = maptiles::get_tiles(frame, provider = provider, zoom = zoom, crop = TRUE, cachedir = cachedir)
  df = terra::as.data.frame(tl, xy = TRUE)
  df$fill = grDevices::rgb(df[[3]], df[[4]], df[[5]], maxColorValue = 255)
  list(df = df[, c("x", "y", "fill")], credit = maptiles::get_credit(provider))
}, error = function(e) { message("no base map (", conditionMessage(e), ")"); NULL })

# ---- slope and contours from USGS 3DEP ----
utm = "EPSG:32613"   # UTM 13N
terr = tryCatch({
  if (!file.exists(dem_file)) {
    e = terra::ext(terra::project(frame, utm)) + 50                         # margin: slope needs neighbours at the edges
    nx = min(4000, ceiling((e$xmax - e$xmin) / 2)); ny = min(4000, ceiling((e$ymax - e$ymin) / 2))   # ~2 m pixels
    url = paste0("https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage?bbox=",
                 paste(c(e$xmin, e$ymin, e$xmax, e$ymax), collapse = ","), "&bboxSR=32613&imageSR=32613&size=", nx, ",", ny,
                 "&format=tiff&pixelType=F32&interpolation=RSP_BilinearInterpolation&f=image")
    utils::download.file(url, dem_file, mode = "wb", quiet = TRUE)
  }
  dem = terra::rast(dem_file); terra::crs(dem) = utm
  slp = terra::terrain(dem, v = "slope", unit = "degrees")
  fr = terra::ext(xr[1], xr[2], yr[1], yr[2])
  slp_m = terra::crop(terra::project(slp, "EPSG:3857", method = "bilinear"), fr)
  dem_m = terra::crop(terra::project(dem, "EPSG:3857", method = "bilinear"), fr)
  sdf = terra::as.data.frame(slp_m, xy = TRUE, na.rm = TRUE); names(sdf)[3] = "slope"
  zdf = terra::as.data.frame(dem_m, xy = TRUE, na.rm = TRUE); names(zdf)[3] = "z"
  at = terra::extract(slp, terra::project(terra::vect(cbind(loc$x, loc$y), crs = "EPSG:3857"), utm))[, 2]
  message(sprintf("slope (3DEP): %.1f-%.1f degrees in the frame; at the %d locations median %.1f (range %.1f-%.1f); elevation %.0f-%.0f m",
                  min(sdf$slope), max(sdf$slope), nrow(loc), median(at), min(at), max(at), min(zdf$z), max(zdf$z)))
  list(slope = sdf, z = zdf)
}, error = function(e) { message("no slope (", conditionMessage(e), ")"); NULL })

# ---- scale bar (bottom right), a round length near 1/5 of the map width ----
k = cos(mean(s$lat) * pi / 180)
nice = as.vector(outer(c(1, 2, 5), 10^(0:5))); len = max(nice[nice <= diff(xr) * k / 5])
seg = len / 2 / k
x0 = xr[2] - 0.06 * diff(xr) - 2 * seg; y0 = yr[1] + 0.10 * diff(yr); bh = 0.012 * diff(yr)
scalebar = list(
  annotate("rect", xmin = x0 - 0.015 * diff(xr), xmax = x0 + 2 * seg + 0.045 * diff(xr), ymin = y0 - 0.075 * diff(yr),
           ymax = y0 + bh + 0.07 * diff(yr), fill = "white", alpha = 0.85),
  annotate("text", x = x0, y = y0 - 0.02 * diff(yr), hjust = 0, vjust = 1, size = 3, label = sprintf("contours every %g m", contour_m)),
  annotate("rect", xmin = x0 + c(0, seg), xmax = x0 + c(seg, 2 * seg), ymin = y0, ymax = y0 + bh,
           fill = c("black", "white"), colour = "black", linewidth = 0.3),
  annotate("text", x = x0 + c(0, seg, 2 * seg), y = y0 + bh + 0.02 * diff(yr), vjust = 0, size = 3,
           label = c("0", paste(len / 2), paste(len, "m"))))

# ---- plot ----
cls = names(class_cols)[names(class_cols) %in% nl$plant_class]
class_cols = class_cols[cls]
n_cls = as.integer(table(factor(nl$plant_class, levels = cls)))
veg_shape = c(Meadow = 21, Shrubs = 24, Trees = 22)
is_meadow = startsWith(cls, "Meadow:")
n_rows = max(sum(is_meadow), sum(!is_meadow))
spacers = if (n_rows > sum(is_meadow)) paste0("spacer", seq_len(n_rows - sum(is_meadow))) else character(0)
leg_breaks = c(cls[is_meadow], spacers, cls[!is_meadow])
leg_vals = c(class_cols, setNames(rep("transparent", length(spacers)), spacers))
leg_labels = ifelse(leg_breaks %in% spacers, "", paste0(leg_breaks, "  [", n_cls[match(leg_breaks, cls)], "]"))
leg_shapes = ifelse(leg_breaks %in% spacers, NA, unname(veg_shape[sub(":.*", "", leg_breaks)]))
point_shapes = c(veg_shape, `drought project plot (2023)` = 23)
n_shape = c(table(factor(nl$vegetation, levels = names(veg_shape))), nrow(dl))
lonb = pretty(range(s$lon), 4); latb = pretty(range(s$lat), 4)
deg = function(v) format(v, nsmall = max(0, -floor(log10(diff(range(v)))) + 1), trim = TRUE)
nl$shape_key = nl$vegetation; dl$shape_key = "drought project plot (2023)"
g = ggplot() +
  (if (!is.null(bm)) geom_raster(data = bm$df, aes(x, y, fill = I(fill)), show.legend = FALSE) else NULL) +
  (if (!is.null(terr)) list(
     ggnewscale::new_scale_fill(),
     geom_raster(data = terr$slope, aes(x, y, fill = cut(slope, c(0, 10, 20, 30, 90), right = FALSE,
                                                            labels = c("0-10", "10-20", "20-30", "30+"))), alpha = 0.45),
     scale_fill_manual(values = c("#f7fbff", "#9ecae1", "#3182bd", "#08306b"), name = "Slope (degrees, USGS 3DEP)", drop = FALSE,
                       guide = guide_legend(order = 3, ncol = 1, override.aes = list(alpha = 0.8))),
     geom_contour(data = terr$z, aes(x, y, z = z), breaks = seq(0, 9000, contour_m), colour = "white", linewidth = 0.25, alpha = 0.7),
     ggnewscale::new_scale_fill()) else NULL) +
  geom_point(data = nl, aes(x, y, fill = plant_class, shape = shape_key), colour = "white", size = 4.3, stroke = 0.7) +
  geom_point(data = dl, aes(x, y, shape = shape_key), fill = "white", colour = "black", size = 4.1, stroke = 0.7) +
  scale_fill_manual(values = leg_vals, breaks = leg_breaks, limits = leg_breaks, name = "NEON locations: vegetation type and plant",
                    labels = leg_labels,
                    guide = guide_legend(order = 1, ncol = 2, byrow = FALSE,
                                         override.aes = list(shape = leg_shapes, colour = ifelse(is.na(leg_shapes), NA, "white"), size = 4.6))) +
  scale_shape_manual(values = point_shapes, breaks = names(point_shapes), name = "Point shape  [locations]",
                     labels = paste0(names(point_shapes), "  [", n_shape, "]"),
                     guide = guide_legend(order = 2, ncol = 1, override.aes = list(fill = c("grey55", "grey55", "grey55", "white"),
                                                                                    colour = c("white", "white", "white", "black"), size = 4.4))) +
  ggrepel::geom_label_repel(data = nl, aes(x, y, label = code), size = 2.9, label.size = 0, fill = "white", alpha = 0.9,
                            label.padding = unit(2, "pt"), min.segment.length = 0, segment.colour = "white", segment.size = 0.3,
                            box.padding = 0.45, point.padding = 0.25, seed = 1, max.overlaps = Inf) +
  geom_segment(data = dsites, aes(x = lx, y = ly, xend = x, yend = y), colour = "white", linewidth = 0.5) +
  geom_label(data = dsites, aes(lx, ly, label = text, vjust = vj), size = 2.8, linewidth = 0, fill = "white", alpha = 0.92,
             label.padding = unit(3, "pt")) +
  scale_x_continuous(breaks = merc(lonb, 0)$x, labels = paste0(deg(abs(lonb)), "°W"), expand = c(0, 0)) +
  scale_y_continuous(breaks = merc(0, latb)$y, labels = paste0(deg(latb), "°N"), expand = c(0, 0)) +
  scalebar +
  coord_fixed(xlim = xr, ylim = yr) +
  labs(x = NULL, y = NULL,
       title = sprintf("Snodgrass metagenome sampling locations: NEON 2018 (%d samples) and drought project 2023 (%d samples)",
                       sum(neon), sum(!neon)),
       caption = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), legend.key = element_rect(fill = NA), plot.caption = element_text(size = 6.5, colour = "grey40"),
        plot.title = element_text(size = 11), legend.position = "bottom", legend.box = "horizontal", legend.box.just = "top",
        legend.justification = "left", legend.title.position = "top", legend.title = element_text(size = 9),
        legend.text = element_text(size = 8), legend.key.size = unit(14, "pt"), legend.key.spacing.y = unit(1, "pt"),
        legend.spacing.x = unit(18, "pt"), legend.margin = margin(0, 0, 0, 0))
asp = diff(yr) / diff(xr)
h = min(14, 9.5 * asp + 3.2)
ggsave(file.path(out_dir, "snodgrass_map.png"), g, width = 10.5, height = h, dpi = 300)
ggsave(file.path(out_dir, "snodgrass_map.pdf"), g, width = 10.5, height = h, device = cairo_pdf)
message(sprintf("Snodgrass: %d samples (NEON %d, drought %d), %d locations, %d plant classes, zoom %d, scale bar %g m -> %s",
                nrow(s), sum(neon), sum(!neon), nrow(loc), length(cls), zoom, len, file.path(out_dir, "snodgrass_map.png")))
