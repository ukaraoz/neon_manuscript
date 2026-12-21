### ER 2018 NEON remote sensing per soil sampling site (NEON AOP lidar topography and hyperspectral vegetation), built
### from the raw data files
### Input (data/ER18/raw/, copied unchanged from /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/):
###   NEON_RS_master_updated_11.28.2023.csv   one row per site (438): site columns (SampleSiteCode, Sampling.Area,
###                                           Site_Name, Collection.Date, Vegetation.Type, Latitude, Longitude, Elevation,
###                                           Easting, Northing), then 17 lidar and 10 hyperspectral columns extracted at
###                                           the site
###   NEON_Plots_metadata.csv                 the 438 sites (sampling area, site name, coordinates, IGSNs); used to check
###                                           the remote sensing file's site columns
### Output: data/ER18/ER_2018_NEON_remote-sensing.csv: one row per site, sorted by SampleSiteCode (the order of the other
###           ER18 tables): SampleSiteCode, Collection.Date, Vegetation.Type, Elevation, Easting, Northing, then the lidar
###           and hyperspectral columns; values copied as text, missing values written NA, no quoting
###         data/ER18/ER_2018_NEON_remote-sensing.source.json: inputs and their MD5s, changes, counts
### Site columns: Sampling.Area, Site_Name, Latitude and Longitude are in the soil table and are dropped here, after checking
###   that they agree with NEON_Plots_metadata.csv; Collection.Date, Vegetation.Type, Elevation, Easting and Northing are
###   kept, after the same check (dates compared as dates: the plots file writes the year with two digits).
### Changes to values (as in read_biogeoremote() in ../misc.R): Lidar_TWI_x5 = Inf -> NA (one site, a flow-accumulation
###   divide by zero).
### Columns (names, long names and units from data/ER18/ER_2018_NEON_variables.xlsx, the corrected dictionary built by
###   make_er18_variables.R; blank = not recorded there).
###   x5 / x9: computed over a 5 x 5 or 9 x 9 cell window.
###   Lidar_Aspect_x5/_x9       aspect, degree
###   Lidar_Curv_x5/_x9         curvature
###   Lidar_Elevation           elevation, m
###   Lidar_FlowAcc_x5/_x9      flow accumulation, cells
###   Lidar_SlopeDeg_x5/_x9     slope, degree
###   Lidar_Srad                solar radiation, Wh m-2 (insolation over a period not documented; the original dictionary
###                             said kW m-2, which the values rule out); estimated over the watershed to replace aspect
###   Lidar_TPI_x5/_x9          topographic position index
###   Lidar_TWI_x5/_x9          topographic wetness index
###   Lidar_UPslope_x5/_x9      upslope area, cells; identical to Lidar_FlowAcc_x5/_x9 at every site
###   Lidar_chm_mosaic          canopy height model mosaic, m
###   Spectr_C                  canopy C, % weight          Spectr_CN     C:N, molar ratio
###   Spectr_LC_map             land cover class code*       Spectr_LMA    leaf mass per area, g m-2
###   Spectr_LWC                leaf water content, unit?** Spectr_N_leaf leaf N, % weight
###   Spectr_NDNI, Spectr_NDVI, Spectr_NDWI, Spectr_RENDVI  normalized difference nitrogen, vegetation, water and red-edge
###                             vegetation indices
###   * codes 41-73 = Class_genus of neon_classes_reference_hyper_lidar.csv; 0 and 30 not in that file
###   ** the original dictionary said %, but values run 173-5,260; unit unknown
### Usage: Rscript scripts/make_er18_remote_sensing.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
raw_dir = "data/ER18/raw"
files = c(rs = "NEON_RS_master_updated_11.28.2023.csv", sites = "NEON_Plots_metadata.csv")
out = "data/ER18/ER_2018_NEON_remote-sensing.csv"

rd = function(f) fread(file.path(repo, raw_dir, f), colClasses = "character", na.strings = c("NA", "", "NaN"),
                       check.names = FALSE, data.table = FALSE)   # both files are ASCII
rs = rd(files[["rs"]]); sites = rd(files[["sites"]])

# sites: the same 438 codes, no duplicates; rows sorted by SampleSiteCode
stopifnot(!anyNA(rs$SampleSiteCode), !anyDuplicated(rs$SampleSiteCode), !anyDuplicated(sites$SampleSiteCode),
          setequal(rs$SampleSiteCode, sites$SampleSiteCode))
rs = rs[order(rs$SampleSiteCode), ]
s = sites[match(rs$SampleSiteCode, sites$SampleSiteCode), ]

# site columns agree with the plots file (numbers as numbers, dates as dates)
same_num = function(a, b) identical(is.na(a), is.na(b)) && all(abs(as.numeric(a) - as.numeric(b)) < 1e-9, na.rm = TRUE)
stopifnot(identical(rs$Sampling.Area, s$Sampling.Area), identical(rs$Site_Name, s$Site_Name),
          identical(rs$Vegetation.Type, s$Vegetation.Type),
          same_num(rs$Latitude, s$Latitude), same_num(rs$Longitude, s$Longitude),
          same_num(rs$Elevation, s$Elevation), same_num(rs$Easting, s$Easting), same_num(rs$Northing, s$Northing),
          identical(as.Date(rs$Collection.Date, "%m/%d/%Y"), as.Date(s$Collection.Date, "%m/%d/%y")))
drop_site = c("Sampling.Area", "Site_Name", "Latitude", "Longitude")
rs = rs[, setdiff(names(rs), drop_site)]

# value fix: infinite topographic wetness index
inf = vapply(rs, function(v) sum(v %in% c("Inf", "-Inf", "inf", "-inf")), integer(1))
stopifnot(all(inf[names(inf) != "Lidar_TWI_x5"] == 0))   # only the known case
n_inf = inf[["Lidar_TWI_x5"]]
inf_sites = rs$SampleSiteCode[rs$Lidar_TWI_x5 %in% c("Inf", "inf")]
rs$Lidar_TWI_x5[rs$Lidar_TWI_x5 %in% c("Inf", "inf")] = NA

stopifnot(!any(vapply(rs, function(v) any(grepl("[,\"]", v)), logical(1))))
fwrite(rs, file.path(repo, out), na = "NA", quote = FALSE, eol = "\n")

md5 = function(f) unname(tools::md5sum(f))
meta = list(raw_dir = raw_dir, copied_from = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote",
            inputs = lapply(files, function(f) list(file = f, md5 = md5(file.path(repo, raw_dir, f)))),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_sites = nrow(rs), n_columns = ncol(rs), dropped_site_columns = drop_site,
            changes = list(Lidar_TWI_x5_Inf_to_NA = n_inf, Lidar_TWI_x5_Inf_sites = inf_sites),
            output = list(file = out, md5 = md5(file.path(repo, out))))
write_json(meta, sub("\\.csv$", ".source.json", file.path(repo, out)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d sites x %d columns; Lidar_TWI_x5 Inf -> NA at %d site(s)\nWrote %s\n", nrow(rs), ncol(rs), n_inf, out))
