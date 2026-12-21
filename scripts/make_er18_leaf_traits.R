### ER 2018 NEON leaf traits, fractional cover and sampled plant per soil sampling site, built from the raw data files
### Input (data/ER18/raw/, copied unchanged from /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/):
###   NEON_LeafTraits_master_11.28.2023.csv   one row per site (438): site columns (SampleSiteCode, Sampling.Area, Site_Name,
###                                           Collection.Date, Vegetation.Type, Latitude, Longitude, Elevation, Easting,
###                                           Northing), leaf traits of the site's sampled plant (d15N, d13C, leaf N and C
###                                           weight %, CN, Leaf_LMA_gm2, Leaf_LWC_per), ground cover (Bare, NPV, PV) and the
###                                           plant (PlantCode, FractionalCover, Family, Genus, Species, PlantGenusSpecies)
###   NEON_Plots_metadata.csv                 the 438 sites (SampleSiteCode, sampling area, site name, coordinates, IGSNs);
###                                           used to check the leaf file's site columns
### Output: data/ER18/ER_2018_NEON_leaf-traits.csv: one row per site, sorted by SampleSiteCode (the order of the ER18 soil
###           table, make_er18_soil_table.R), SampleSiteCode, Collection.Date, Vegetation.Type, Elevation, Easting, Northing,
###           then the leaf trait, cover and plant columns; values copied as text, missing values written NA, no quoting
###         data/ER18/ER_2018_NEON_leaf-traits.source.json: inputs and their MD5s, changes, counts
### Site columns: Sampling.Area, Site_Name, Latitude and Longitude are in the soil table and are dropped here, after checking
###   that they agree with NEON_Plots_metadata.csv; Collection.Date, Vegetation.Type, Elevation, Easting and Northing are
###   kept, after the same check (dates compared as dates: the plots file writes the year with two digits).
### Changes to values (as in read_biogeoremote() in ../misc.R): Genus "Artemisia " -> "Artemisia" (trailing space, 3 sites),
###   and the double space this left in PlantGenusSpecies. "Tridentata" (capital T, same sites) is left as in the raw file.
### Units: d15N, d13C per mil; Leaf_N_weight_percent, Leaf_C_weight_percent %; CN molar C:N ratio (= mass C/N x 14/12 at every site); Bare, NPV (non-photosynthetic
###   vegetation), PV (photosynthetic vegetation) and FractionalCover % cover; Leaf_LMA_gm2 leaf mass per area g m-2;
###   Leaf_LWC_per leaf water content %
### Usage: Rscript scripts/make_er18_leaf_traits.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
raw_dir = "data/ER18/raw"
files = c(leaf = "NEON_LeafTraits_master_11.28.2023.csv", sites = "NEON_Plots_metadata.csv")
out = "data/ER18/ER_2018_NEON_leaf-traits.csv"

rd = function(f) fread(file.path(repo, raw_dir, f), colClasses = "character", na.strings = c("NA", "", "NaN"),
                       check.names = FALSE, data.table = FALSE)   # both files are ASCII
leaf = rd(files[["leaf"]]); sites = rd(files[["sites"]])

# sites: the same 438 codes, no duplicates; rows sorted by SampleSiteCode
stopifnot(!anyNA(leaf$SampleSiteCode), !anyDuplicated(leaf$SampleSiteCode), !anyDuplicated(sites$SampleSiteCode),
          setequal(leaf$SampleSiteCode, sites$SampleSiteCode))
leaf = leaf[order(leaf$SampleSiteCode), ]
s = sites[match(leaf$SampleSiteCode, sites$SampleSiteCode), ]

# site columns agree with the plots file (numbers as numbers, dates as dates)
same_num = function(a, b) identical(is.na(a), is.na(b)) && all(abs(as.numeric(a) - as.numeric(b)) < 1e-9, na.rm = TRUE)
stopifnot(identical(leaf$Sampling.Area, s$Sampling.Area), identical(leaf$Site_Name, s$Site_Name),
          identical(leaf$Vegetation.Type, s$Vegetation.Type),
          same_num(leaf$Latitude, s$Latitude), same_num(leaf$Longitude, s$Longitude),
          same_num(leaf$Elevation, s$Elevation), same_num(leaf$Easting, s$Easting), same_num(leaf$Northing, s$Northing),
          identical(as.Date(leaf$Collection.Date, "%m/%d/%Y"), as.Date(s$Collection.Date, "%m/%d/%y")))
leaf = leaf[, setdiff(names(leaf), c("Sampling.Area", "Site_Name", "Latitude", "Longitude"))]

# value fix: Artemisia genus with a trailing space
n_art = sum(leaf$Genus %in% "Artemisia ")
leaf$Genus[leaf$Genus %in% "Artemisia "] = "Artemisia"
leaf$PlantGenusSpecies = sub("^Artemisia  ", "Artemisia ", leaf$PlantGenusSpecies)

stopifnot(!any(vapply(leaf, function(v) any(grepl("[,\"]", v)), logical(1))))
fwrite(leaf, file.path(repo, out), na = "NA", quote = FALSE, eol = "\n")

md5 = function(f) unname(tools::md5sum(f))
meta = list(raw_dir = raw_dir, copied_from = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote",
            inputs = lapply(files, function(f) list(file = f, md5 = md5(file.path(repo, raw_dir, f)))),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_sites = nrow(leaf), n_columns = ncol(leaf),
            dropped_site_columns = c("Sampling.Area", "Site_Name", "Latitude", "Longitude"),
            changes = list(Artemisia_trailing_space_fixed = n_art),
            output = list(file = out, md5 = md5(file.path(repo, out))))
write_json(meta, sub("\\.csv$", ".source.json", file.path(repo, out)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d sites x %d columns; Artemisia genus fixed at %d sites\nWrote %s\n", nrow(leaf), ncol(leaf), n_art, out))
