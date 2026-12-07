### East River 2018 NEON soil sampling sites: remote sensing, leaf traits and vegetation tables, keyed by SampleSiteCode
### like data/ER_2018_NEON_soil-physical-chemical-measurements.csv (the soil table) and the 250 ER 2018 soil samples of
### results/er_community_traits/ER_community_microbial_traits*.csv (see make_er_community_traits.R)
### Input (raw data, /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/; the files read_biogeoremote() in
###   ../misc.R reads):
###   NEON_RS_master_updated_11.28.2023.csv       remote sensing (lidar topography, hyperspectral), 438 sites
###   NEON_LeafTraits_master_11.28.2023.csv       leaf traits, fractional cover and the sampled plant, 438 sites
###   plant-metadata.txt                          plant metadata, one row per plant-id = Vegetation.Type:PlantCode:Genus Species
### Output (in data/, rows in the order of the soil table, values copied as text):
###   ER_2018_NEON_remote-sensing.csv   SampleSiteCode, then the remote sensing columns
###   ER_2018_NEON_leaf-traits.csv      SampleSiteCode, then the leaf trait and plant columns
###   ER_2018_NEON_vegetation.csv       SampleSiteCode, plant-id, then the plant metadata of the site's plant
###   ER_2018_NEON_site-tables.source.json   inputs and MD5s, checks, changes
### The site columns the soil table already has (Sampling.Area, Site_Name, Latitude, Longitude) are dropped after checking
###   that they agree with it; the other site columns (Collection.Date, Vegetation.Type, Elevation, Easting, Northing) are
###   kept in both the remote sensing and the leaf trait tables, after checking that the two agree.
### Changes to values, as in read_biogeoremote(): Lidar_TWI_x5 = Inf -> NA (one site); Genus "Artemisia " -> "Artemisia"
###   (trailing space, also in PlantGenusSpecies). Missing values are written as NA.
### Usage: Rscript scripts/make_er_neon_site_tables.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
raw = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote"
files = c(rs = "NEON_RS_master_updated_11.28.2023.csv", lt = "NEON_LeafTraits_master_11.28.2023.csv", plants = "plant-metadata.txt")
soil_csv = "data/ER_2018_NEON_soil-physical-chemical-measurements.csv"
traits_csv = "results/er_community_traits/ER_community_microbial_traits.csv"

rd = function(f, sep = ",") fread(f, sep = sep, colClasses = "character", na.strings = c("NA", ""), check.names = FALSE,
                                  data.table = FALSE)   # all ASCII
soil = rd(file.path(repo, soil_csv))
rs = rd(file.path(raw, files[["rs"]]))
lt = rd(file.path(raw, files[["lt"]]))
plants = rd(file.path(raw, files[["plants"]]), sep = "\t")

# SampleSiteCode: the same 438 sites in every table, no duplicates; output in soil-table order
codes = soil$SampleSiteCode
stopifnot(!anyDuplicated(codes), !anyDuplicated(rs$SampleSiteCode), !anyDuplicated(lt$SampleSiteCode),
          setequal(rs$SampleSiteCode, codes), setequal(lt$SampleSiteCode, codes))
rs = rs[match(codes, rs$SampleSiteCode), ]
lt = lt[match(codes, lt$SampleSiteCode), ]
tr = fread(file.path(repo, traits_csv), select = 1, data.table = FALSE)[[1]]
n_traits_matched = sum(tr %in% codes)

# site columns: agree with the soil table (numbers compared as numbers), and between the two raw tables
same = function(a, b) { na = is.na(a) | is.na(b); all(is.na(a) == is.na(b)) &&
  all(ifelse(na, TRUE, a == b | abs(suppressWarnings(as.numeric(a) - as.numeric(b))) < 1e-9), na.rm = TRUE) }
for (x in list(rs, lt)) {
  stopifnot(same(x$Sampling.Area, soil$`Sampling Area`), same(x$Site_Name, soil$`Site Name`),
            same(x$Latitude, soil$Latitude), same(x$Longitude, soil$Longitude))
}
kept_site = c("Collection.Date", "Vegetation.Type", "Elevation", "Easting", "Northing")
for (v in kept_site) stopifnot(same(rs[[v]], lt[[v]]))
drop_site = c("Sampling.Area", "Site_Name", "Latitude", "Longitude")
rs = rs[, setdiff(names(rs), drop_site)]
lt = lt[, setdiff(names(lt), drop_site)]

# value fixes
n_inf = sum(rs$Lidar_TWI_x5 %in% c("Inf", "inf"), na.rm = TRUE)
rs$Lidar_TWI_x5[rs$Lidar_TWI_x5 %in% c("Inf", "inf")] = NA
n_art = sum(grepl("^Artemisia $", lt$Genus))
lt$Genus = sub("^Artemisia $", "Artemisia", lt$Genus)
lt$PlantGenusSpecies = sub("^Artemisia  ", "Artemisia ", lt$PlantGenusSpecies)

# vegetation: the site's plant-id and its metadata
stopifnot(!anyDuplicated(plants$`plant-id`))
pid = paste0(lt$Vegetation.Type, ":", lt$PlantCode, ":", lt$Genus, " ", lt$Species)
stopifnot(all(pid %in% plants$`plant-id`))
veg = data.frame(SampleSiteCode = codes, plants[match(pid, plants$`plant-id`), ], check.names = FALSE)

out = c(rs = "data/ER_2018_NEON_remote-sensing.csv", lt = "data/ER_2018_NEON_leaf-traits.csv", veg = "data/ER_2018_NEON_vegetation.csv")
# written unquoted with NA for missing, like the soil table (no field contains a comma or a quote)
wr = function(x, f) { stopifnot(!any(vapply(x, function(v) any(grepl("[,\"]", v)), logical(1))))
  fwrite(x, file.path(repo, f), na = "NA", quote = FALSE, eol = "\n") }
wr(rs, out[["rs"]]); wr(lt, out[["lt"]]); wr(veg, out[["veg"]])

md5 = function(f) unname(tools::md5sum(f))
meta = list(raw_dir = raw, inputs = lapply(files, function(f) list(file = f, md5 = md5(file.path(raw, f)))),
            soil_table = soil_csv, soil_table_md5 = md5(file.path(repo, soil_csv)),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_sites = length(codes), n_community_trait_samples_matched = n_traits_matched,
            checks = c("same 438 SampleSiteCodes in the soil, remote sensing and leaf trait tables",
                       "Sampling Area, Site Name, Latitude, Longitude agree with the soil table (then dropped)",
                       "Collection.Date, Vegetation.Type, Elevation, Easting, Northing agree between remote sensing and leaf traits",
                       "every site's plant-id is in plant-metadata.txt"),
            changes = list(Lidar_TWI_x5_Inf_to_NA = n_inf, Artemisia_trailing_space_fixed = n_art),
            outputs = lapply(out, function(f) list(file = f, md5 = md5(file.path(repo, f)))))
write_json(meta, file.path(repo, "data/ER_2018_NEON_site-tables.source.json"), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d sites (%d of them in the community trait table)\n", length(codes), n_traits_matched))
cat(sprintf("remote sensing: %d columns; leaf traits: %d columns; vegetation: %d columns\n", ncol(rs), ncol(lt), ncol(veg)))
cat(sprintf("Lidar_TWI_x5 Inf -> NA: %d; Artemisia genus fixed: %d\n", n_inf, n_art))
cat(paste("Wrote", c(out, "data/ER_2018_NEON_site-tables.source.json")), sep = "\n")
