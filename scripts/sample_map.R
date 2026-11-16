#########
### Map of the metagenome samples behind the coverage columns of bins2traits_final_wcoverage.txt
### (data/fastq2metadata.tsv; 977 FASTQs -> 904 samples, 899 with coordinates, all in the
### East River watershed, CO).
###   1. static figure: hillshaded terrain (AWS Terrain Tiles via elevatr), sample locations
###      (point size = number of samples at a location), scale bar, north arrow, Colorado locator
###   2. interactive map (leaflet, saved as a self-contained HTML): click a location for its samples
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(terra)
  library(ggplot2)
  library(ggspatial)
  library(patchwork)
})
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(base, "results/sample_map")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

########################
# 1. sample locations
########################
fq = read.delim(file.path(base, "data/fastq2metadata.tsv"), check.names = FALSE, quote = "")
samples = fq %>%
  dplyr::filter(use, match_status != "not in metadata") %>%
  dplyr::group_by(project, sample) %>%
  dplyr::summarise(n_fastq = dplyr::n(),
                   across(c(latitude, longitude, `altitude (m)`, `depth (cm)`, sampling_date, `Site Name`,
                            vegetation, vegetation_stream), ~ dplyr::first(.x)),
                   .groups = "drop")
no_coord = samples %>% dplyr::filter(is.na(latitude) | is.na(longitude))
message(nrow(samples), " samples; ", nrow(no_coord), " without coordinates (",
        paste(unique(no_coord$project), collapse = ", "), ")")
samples = samples %>% dplyr::filter(!is.na(latitude), !is.na(longitude))

# samples at (practically) the same location are drawn as one point
locations = samples %>%
  dplyr::mutate(lat_r = round(latitude, 4), lon_r = round(longitude, 4)) %>%
  dplyr::group_by(lat_r, lon_r) %>%
  dplyr::summarise(latitude = mean(latitude), longitude = mean(longitude), n_samples = dplyr::n(),
                   projects = paste(sort(unique(project)), collapse = "; "), .groups = "drop")
message(nrow(samples), " samples at ", nrow(locations), " locations")
write.table(samples, file.path(out_dir, "sample_locations.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

pts = sf::st_as_sf(locations, coords = c("longitude", "latitude"), crs = 4326)
# map extent: sample bounding box + ~1.5 km margin, in UTM 13N
pts_utm = sf::st_transform(pts, 32613)
bb = sf::st_bbox(pts_utm)
margin = 1500
bb_poly = sf::st_as_sfc(sf::st_bbox(c(xmin = bb[["xmin"]] - margin, ymin = bb[["ymin"]] - margin,
                                      xmax = bb[["xmax"]] + margin, ymax = bb[["ymax"]] + margin), crs = 32613))

########################
# 2. terrain (cached)
########################
dem_file = file.path(out_dir, "dem_eastriver_z12.tif")
if(!file.exists(dem_file)) {
  dem_raw = elevatr::get_elev_raster(sf::st_transform(bb_poly, 4326) %>% sf::st_as_sf(), z = 12,
                                     src = "aws", clip = "bbox", verbose = FALSE)
  terra::writeRaster(terra::rast(dem_raw), dem_file, overwrite = TRUE)
}
dem = terra::project(terra::rast(dem_file), "EPSG:32613")
dem = terra::crop(dem, terra::vect(bb_poly))
slope = terra::terrain(dem, "slope", unit = "radians")
aspect = terra::terrain(dem, "aspect", unit = "radians")
hill = terra::shade(slope, aspect, angle = 40, direction = 315)
hill_df = as.data.frame(hill, xy = TRUE, na.rm = TRUE); names(hill_df)[3] = "hillshade"
dem_df = as.data.frame(dem, xy = TRUE, na.rm = TRUE); names(dem_df)[3] = "elevation"

########################
# 3. static figure
########################
pts_xy = cbind(sf::st_drop_geometry(pts_utm), sf::st_coordinates(pts_utm))
size_breaks = c(1, 5, 10, 25, 50)
size_breaks = size_breaks[size_breaks <= max(locations$n_samples)]
# layers shared by both static maps: samples, scale bar, north arrow, extent, theme
sample_layers = function(bar_colour, caption) list(
  geom_point(data = pts_xy, aes(x = X, y = Y, size = n_samples), shape = 21, fill = "#D7301F",
             colour = "white", stroke = 0.4, alpha = 0.9),
  scale_size_area(name = "samples at\nlocation", breaks = size_breaks, max_size = 7),
  ggspatial::annotation_scale(location = "bl", width_hint = 0.25, style = "ticks",
                              line_col = bar_colour, text_col = bar_colour),
  ggspatial::annotation_north_arrow(location = "br", which_north = "true", height = unit(1, "cm"), width = unit(0.8, "cm"),
                                    style = ggspatial::north_arrow_minimal(line_col = bar_colour, text_col = bar_colour)),
  coord_sf(crs = 32613, datum = 4326, expand = FALSE, xlim = range(hill_df$x), ylim = range(hill_df$y)),
  labs(x = NULL, y = NULL, caption = caption),
  theme_bw(base_size = 12),
  theme(panel.background = element_rect(fill = "white"), legend.position = "right",
        plot.caption = element_text(size = 8, colour = "grey30")))

# (a) hillshade + contours
p_hillshade = ggplot() +
  geom_raster(data = hill_df, aes(x = x, y = y, alpha = hillshade), fill = "grey10", show.legend = FALSE) +
  scale_alpha(range = c(0.75, 0)) +
  geom_contour(data = dem_df, aes(x = x, y = y, z = elevation), breaks = seq(2400, 4200, by = 200),
               colour = "grey35", linewidth = 0.15) +
  sample_layers("black", sprintf("%d samples at %d locations; contours every 200 m; elevation: AWS Terrain Tiles (z = 12)",
                                 nrow(samples), nrow(locations)))

# (b) USGS National Map imagery (USGSImageryOnly, z = 14, ~7.4 m/px: finer than the ~12 m per
#     figure pixel) with our own place labels. USGSImageryTopo (imagery + names) is not used for
#     the main map: it lays a semi-transparent white wash over the imagery (hazy, with darker
#     rectangles where the wash is absent) and its labels are too small at figure size.
# tile URLs have no file extension, so the format (JPEG) is declared explicitly and the
# sources are registered with rosm under names that annotation_map_tile() can use
rosm::register_tile_source(
  usgs_imageryonly = rosm::source_from_url_format(
    "https://basemap.nationalmap.gov/arcgis/rest/services/USGSImageryOnly/MapServer/tile/${z}/${y}/${x}",
    attribution = "USGS The National Map", extension = "jpg"),
  usgs_imagerytopo = rosm::source_from_url_format(
    "https://basemap.nationalmap.gov/arcgis/rest/services/USGSImageryTopo/MapServer/tile/${z}/${y}/${x}",
    attribution = "USGS The National Map", extension = "jpg"))
usgs_imageryonly = "usgs_imageryonly"
usgs_imagerytopo = "usgs_imagerytopo"   # used for the small locator inset (state names)
tile_cache = file.path(out_dir, "tile_cache")

# place labels: coordinates from USGS GNIS (The National Map geonames service, retrieved 2026-11-14);
# river labels are placed on the channel (GNIS stream points are the mouths, outside the map)
place_labels = tibble::tribble(
  ~name,                 ~type,    ~lon,       ~lat,     ~angle,
  "Crested Butte",       "town",   -106.9878,  38.86972,   0,
  "Mt. Crested Butte",   "town",   -106.9695,  38.90863,   0,
  "Gothic",              "town",   -106.9898,  38.95916,   0,
  "Pittsburg",           "town",   -107.0626,  38.95222,   0,
  "Elkton",              "town",   -107.0334,  38.96361,   0,
  "Gothic Mtn",          "summit", -107.0106,  38.95603,   0,
  "Snodgrass Mtn",       "summit", -106.9904,  38.93284,   0,
  "Mt. Emmons",          "summit", -107.0512,  38.88646,   0,
  "Avery Peak",          "summit", -106.9752,  38.98658,   0,
  "Crested Butte (peak)","summit", -106.9437,  38.88338,   0,
  "Mt. Baldy",           "summit", -107.0461,  38.99357,   0,
  "Emerald Lake",        "lake",   -107.0427,  39.01011,   0,
  "East River",          "river",  -106.9650,  38.93400, -40,
  "Slate River",         "river",  -107.0510,  38.93500, -68)
labels_utm = sf::st_as_sf(place_labels, coords = c("lon", "lat"), crs = 4326) %>% sf::st_transform(32613)
labels_xy = cbind(sf::st_drop_geometry(labels_utm), sf::st_coordinates(labels_utm)) %>%
  # label position relative to the feature (m): above by default; moved where samples are close
  dplyr::mutate(dx = dplyr::case_when(name == "Pittsburg" ~ 200, TRUE ~ 0),
                dy = dplyr::case_when(type %in% c("river", "lake") ~ 0, name == "Gothic" ~ 600,
                                      name == "Pittsburg" ~ -60, TRUE ~ 260),
                hjust = dplyr::case_when(name == "Pittsburg" ~ 0, TRUE ~ 0.5),
                lx = X + dx, ly = Y + dy)
label_box = list(size = 3, fill = scales::alpha("black", 0.45), linewidth = 0,
                 label.padding = unit(0.12, "lines"), label.r = unit(0.08, "lines"))
label_layers = list(
  # point features: town = white square, summit = white triangle
  geom_point(data = labels_xy %>% dplyr::filter(type %in% c("town", "summit")),
             aes(x = X, y = Y, shape = type), fill = "white", colour = "black", size = 2, stroke = 0.4, show.legend = FALSE),
  scale_shape_manual(values = c(town = 22, summit = 24)),
  do.call(geom_label, c(list(data = labels_xy %>% dplyr::filter(type %in% c("town", "summit")),
                             mapping = aes(x = lx, y = ly, label = name, hjust = hjust,
                                           fontface = ifelse(type == "town", "bold", "plain")),
                             colour = "white"), label_box)),
  do.call(geom_label, c(list(data = labels_xy %>% dplyr::filter(type %in% c("river", "lake")),
                             mapping = aes(x = lx, y = ly, label = name, angle = angle),
                             fontface = "italic", colour = "#BFE6FF"), label_box)))

# labels are drawn after the samples so that they stay readable
p_imagery = ggplot() +
  ggspatial::annotation_map_tile(type = usgs_imageryonly, zoom = 14, cachedir = tile_cache, progress = "none") +
  sample_layers("white", sprintf("%d samples at %d locations; imagery: USGS The National Map (USGSImageryOnly, z = 14); place names: USGS GNIS",
                                 nrow(samples), nrow(locations))) +
  label_layers

# locator: Colorado on a base map (USGS imagery with names, z = 6), state outlines,
# study area as a red marker (drawn larger than the ~15 x 18 km extent so it is visible), framed
states = sf::st_as_sf(maps::map("state", plot = FALSE, fill = TRUE))
co = states %>% dplyr::filter(ID == "colorado")
box_ll = sf::st_transform(bb_poly, 4326)
p_loc = ggplot() +
  ggspatial::annotation_map_tile(type = usgs_imagerytopo, zoom = 6, cachedir = tile_cache, progress = "none") +
  geom_sf(data = states, fill = NA, colour = "white", linewidth = 0.3) +
  geom_sf(data = co, fill = NA, colour = "white", linewidth = 0.9) +
  geom_sf(data = sf::st_buffer(sf::st_centroid(box_ll), 15000), fill = "#D7301F", colour = "white", linewidth = 0.4) +
  coord_sf(crs = 4326, xlim = c(-110.5, -100.5), ylim = c(36.3, 41.7), expand = FALSE) +
  theme_void() +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = 1.2),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(2, 2, 2, 2))

# locator in the top-right corner of the panel (no samples there)
add_locator = function(p) p + patchwork::inset_element(p_loc, left = 0.72, bottom = 0.75, right = 0.99, top = 0.99, align_to = "panel")
# main figure: USGS imagery with place names; hillshade version kept as an alternative
ggsave(file.path(out_dir, "sample_map.png"), add_locator(p_imagery), width = 9, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "sample_map.pdf"), add_locator(p_imagery), width = 9, height = 8, bg = "white")
ggsave(file.path(out_dir, "sample_map_hillshade.png"), add_locator(p_hillshade), width = 9, height = 8, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "sample_map_hillshade.pdf"), add_locator(p_hillshade), width = 9, height = 8, bg = "white")

########################
# 4. interactive map
########################
popup_tbl = samples %>%
  dplyr::mutate(lat_r = round(latitude, 4), lon_r = round(longitude, 4)) %>%
  dplyr::group_by(lat_r, lon_r) %>%
  dplyr::summarise(popup = paste0(
    "<b>", dplyr::n(), " sample(s)</b><br>",
    paste0(sprintf("%s &mdash; %s%s%s%s", sample, project,
                   ifelse(is.na(sampling_date), "", paste0("; ", sampling_date)),
                   ifelse(is.na(`depth (cm)`), "", paste0("; ", `depth (cm)`, " cm")),
                   ifelse(is.na(vegetation) | vegetation == "", "", paste0("; ", vegetation))),
           collapse = "<br>")), .groups = "drop")
loc_popup = locations %>% dplyr::left_join(popup_tbl, by = c("lat_r", "lon_r"))
m = leaflet::leaflet(loc_popup) %>%
  # first base layer = default: USGS National Map aerial imagery with place names and contours
  leaflet::addProviderTiles(leaflet::providers$USGS.USImageryTopo, group = "USGS imagery + names") %>%
  leaflet::addProviderTiles(leaflet::providers$USGS.USImagery, group = "USGS imagery") %>%
  leaflet::addProviderTiles(leaflet::providers$OpenTopoMap, group = "Topographic") %>%
  leaflet::addProviderTiles(leaflet::providers$Esri.WorldImagery, group = "Satellite") %>%
  leaflet::addProviderTiles(leaflet::providers$OpenStreetMap, group = "Streets") %>%
  leaflet::addCircleMarkers(lng = ~longitude, lat = ~latitude, radius = ~3 + 2 * sqrt(n_samples),
                            color = "white", weight = 1, fillColor = "#D7301F", fillOpacity = 0.85,
                            popup = ~popup, label = ~paste0(n_samples, " sample(s)")) %>%
  leaflet::addLayersControl(baseGroups = c("USGS imagery + names", "USGS imagery", "Topographic", "Satellite", "Streets"),
                            options = leaflet::layersControlOptions(collapsed = FALSE)) %>%
  leaflet::addScaleBar(position = "bottomleft")
htmlwidgets::saveWidget(m, file.path(out_dir, "sample_map_interactive.html"), selfcontained = TRUE,
                        title = "East River sample map")
unlink(file.path(out_dir, "sample_map_interactive_files"), recursive = TRUE)
message("outputs in ", out_dir)
