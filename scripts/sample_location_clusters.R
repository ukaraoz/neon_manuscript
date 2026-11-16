#########
### Cluster the unique sample locations by proximity and propose a label for each cluster.
###   - unique locations: coordinates rounded to 4 decimals (~10 m), as in sample_map.R
###   - clusters: single-linkage on UTM 13N coordinates, cut at cluster_cutoff_m
###     (single linkage: locations closer than the cutoff, directly or through a chain, join)
###   - proposed label: NEON `Site Name` if the cluster has NEON samples (several NEON sites
###     joined with " / "), otherwise the site of the project with most samples in the cluster
### Outputs (results/sample_map/):
###   location_clusters.tsv           one row per cluster: label, size, projects/sites in it
###   location2cluster.tsv            unique location -> cluster
###   scratch_location_clusters.png   scratch map for checking clusters and labels
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(terra)
  library(ggplot2)
  library(ggrepel)
})
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
out_dir = file.path(base, "results/sample_map")
cluster_cutoff_m = 500

########################
# 1. samples with a site description per project
########################
fq = read.delim(file.path(base, "data/fastq2metadata.tsv"), check.names = FALSE, quote = "")
s = fq %>%
  dplyr::filter(use, match_status != "not in metadata") %>%
  dplyr::group_by(project, sample) %>%
  dplyr::summarise(across(everything(), dplyr::first), .groups = "drop") %>%
  dplyr::filter(!is.na(latitude), !is.na(longitude)) %>%
  dplyr::mutate(
    project_short = dplyr::case_when(
      grepl("brodie-neon", project) ~ "NEON",
      grepl("banfield-floodplain", project) ~ "floodplain",
      grepl("banfield-plant_types", project) ~ "plant types",
      grepl("hillslope_transect", project) ~ "hillslope transect",
      grepl("banfield-drought", project) ~ "drought",
      grepl("brodie-snowmelt", project) ~ "snowmelt",
      grepl("keiluweit", project) ~ "floodplain time series",
      grepl("kivlin", project) ~ "warming",
      grepl("tas-riverwater", project) ~ "river water",
      grepl("boye-slateriver", project) ~ "Slate River",
      grepl("WHONDRS", project) ~ "WHONDRS",
      grepl("sharp", project) ~ "Sharp",
      grepl("wrighton-shale", project) ~ "Mancos shale",
      TRUE ~ project),
    site = dplyr::case_when(
      project_short == "NEON" ~ dplyr::coalesce(dplyr::na_if(`Site Name`, ""), "NEON (no site name)"),
      project_short == "floodplain" ~ paste0("meander ", sub(" .*", "", meander_stream)),
      project_short == "plant types" ~ paste(vegetation_stream, "vegetation"),
      project_short == "drought" ~ paste("drought site", drought_site),
      project_short == "snowmelt" ~ "snowmelt transect",
      project_short == "hillslope transect" ~ "PLM transect",
      project_short == "floodplain time series" ~ "meander time series",
      project_short == "river water" ~ sub("^river water-", "river water ", `Site Name`),
      TRUE ~ project_short))
xy = sf::st_coordinates(sf::st_transform(sf::st_as_sf(s, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE), 32613))
s$X = xy[, 1]; s$Y = xy[, 2]

########################
# 2. unique locations -> proximity clusters
########################
loc = s %>%
  dplyr::mutate(lat_r = round(latitude, 4), lon_r = round(longitude, 4)) %>%
  dplyr::group_by(lat_r, lon_r) %>%
  dplyr::summarise(latitude = mean(latitude), longitude = mean(longitude), X = mean(X), Y = mean(Y),
                   n_samples = dplyr::n(), .groups = "drop")
h = hclust(dist(cbind(loc$X, loc$Y)), method = "single")
loc$cluster_raw = cutree(h, h = cluster_cutoff_m)
s = s %>% dplyr::mutate(lat_r = round(latitude, 4), lon_r = round(longitude, 4)) %>%
  dplyr::left_join(loc %>% dplyr::select(lat_r, lon_r, cluster_raw), by = c("lat_r", "lon_r"))

########################
# 3. cluster composition and proposed labels
########################
paste_counts = function(x) { t = sort(table(x), decreasing = TRUE); paste0(names(t), " (", as.integer(t), ")", collapse = "; ") }
clusters = s %>%
  dplyr::group_by(cluster_raw) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),
    n_locations = dplyr::n_distinct(paste(lat_r, lon_r)),
    extent_m = if (dplyr::n() > 1) round(max(dist(cbind(X, Y)))) else 0,
    X = mean(X), Y = mean(Y), latitude = mean(latitude), longitude = mean(longitude),
    neon_sites = { v = site[project_short == "NEON"]; if (length(v)) paste(names(sort(table(v), decreasing = TRUE)), collapse = " / ") else NA_character_ },
    top_site = names(sort(table(site), decreasing = TRUE))[1],
    neon_only = all(project_short == "NEON"),
    projects = paste_counts(project_short),
    sites = paste_counts(site),
    .groups = "drop") %>%
  dplyr::mutate(proposed_label = dplyr::coalesce(neon_sites, top_site)) %>%
  # number clusters from north-west to south-east for a readable order
  dplyr::arrange(desc(round(Y, -3)), X) %>%
  dplyr::mutate(cluster = sprintf("C%02d", dplyr::row_number()))
loc = loc %>% dplyr::left_join(clusters %>% dplyr::select(cluster_raw, cluster, proposed_label), by = "cluster_raw")

write.table(clusters %>% dplyr::select(cluster, proposed_label, neon_only, n_samples, n_locations, extent_m, latitude, longitude, projects, sites),
            file.path(out_dir, "location_clusters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(loc %>% dplyr::select(lat_r, lon_r, latitude, longitude, n_samples, cluster, proposed_label),
            file.path(out_dir, "location2cluster.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(loc), " unique locations -> ", nrow(clusters), " clusters at ", cluster_cutoff_m, " m")

########################
# 4. scratch map: locations colored by cluster, cluster hulls, proposed labels
########################
dem = terra::project(terra::rast(file.path(out_dir, "dem_eastriver_z12.tif")), "EPSG:32613")
ext = terra::ext(min(loc$X) - 1500, max(loc$X) + 1500, min(loc$Y) - 1500, max(loc$Y) + 1500)
dem = terra::crop(dem, ext)
hill = terra::shade(terra::terrain(dem, "slope", unit = "radians"), terra::terrain(dem, "aspect", unit = "radians"), 40, 315)
hill_df = as.data.frame(hill, xy = TRUE, na.rm = TRUE); names(hill_df)[3] = "hillshade"

hulls = sf::st_as_sf(loc, coords = c("X", "Y"), crs = 32613) %>%
  dplyr::group_by(cluster) %>% dplyr::summarise(.groups = "drop") %>%
  sf::st_convex_hull() %>% sf::st_buffer(120)
set.seed(1)
cl_cols = setNames(sample(grDevices::hcl.colors(nrow(clusters), "Dynamic")), clusters$cluster)
p = ggplot() +
  geom_raster(data = hill_df, aes(x = x, y = y, alpha = hillshade), fill = "grey10", show.legend = FALSE) +
  scale_alpha(range = c(0.6, 0)) +
  geom_sf(data = hulls, aes(colour = cluster), fill = NA, linewidth = 0.5, show.legend = FALSE) +
  geom_point(data = loc, aes(x = X, y = Y, colour = cluster, size = n_samples), alpha = 0.9, show.legend = FALSE) +
  scale_size_area(max_size = 5) +
  scale_colour_manual(values = cl_cols) +
  # labels drawn twice with identical layout (same data, seed, size, padding): first the boxes with the
  # border colour (red = NEON-only cluster), then black text on top (ggrepel colours text and border together)
  ggrepel::geom_label_repel(data = clusters, aes(x = X, y = Y, label = paste0(cluster, ": ", proposed_label, " (", n_samples, ")"),
                                                 colour = I(ifelse(neon_only, "red", "black"))),
                            size = 2.6, fill = scales::alpha("white", 0.85), label.size = 0.5, min.segment.length = 0,
                            box.padding = 0.4, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  ggrepel::geom_label_repel(data = clusters, aes(x = X, y = Y, label = paste0(cluster, ": ", proposed_label, " (", n_samples, ")")),
                            colour = "black", size = 2.6, fill = NA, label.size = 0, min.segment.length = 0,
                            box.padding = 0.4, max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  coord_sf(crs = 32613, datum = 4326, expand = FALSE) +
  labs(x = NULL, y = NULL,
       title = sprintf("SCRATCH: %d unique locations in %d proximity clusters (single linkage, %d m)",
                       nrow(loc), nrow(clusters), cluster_cutoff_m),
       subtitle = "label = cluster id: proposed label (samples); NEON clusters use the NEON site name") +
  theme_bw(base_size = 10)
ggsave(file.path(out_dir, "scratch_location_clusters.png"), p, width = 11, height = 10, dpi = 200, bg = "white")
print(clusters %>% dplyr::select(cluster, proposed_label, n_samples, n_locations, extent_m, sites) %>% as.data.frame(), right = FALSE)
