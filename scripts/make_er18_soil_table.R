### ER 2018 NEON soil physical and chemical measurements (the ESS-DIVE soil table), built from the raw data files
### Input (data/ER18/raw/, copied unchanged from /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/):
###   NEON_Plots_metadata.csv               the 438 soil sampling sites: SampleSiteCode, Sampling.Area, Site_Name and the
###                                         soil sample IGSN (column IGSN-NEON-soil-2018)
###   NEON_soil_bgc_master_11.28.2023.csv   soil measurements of the 438 sites (Brodie lab): latitude/longitude, bulk density,
###                                         water content, microbial biomass, extractable C and N, DNA yield, C fractions,
###                                         total N, pH
###   NEON_master.bgc_RS_11.18.2022.csv     older combined table; only for x_LOI (soil organic matter loss on ignition, %),
###                                         which the 2023 file lacks. It has 427 of the 438 sites: the 11 sites without GPS
###                                         coordinates (049, 159, 175, 203, 209, 210, 230, 231, 339, 350, 380) are missing
###                                         and get NA; its NaN (division by zero) is written NA
### Output: data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv: one row per site, in the order of the 2023
###           soil file (sorted by SampleSiteCode), columns renamed to the ESS-DIVE names (see `columns` below), values
###           copied as text, missing values written NA, no quoting (the script stops if a value contains a comma or quote)
###         data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.source.json: inputs and their MD5s, counts
### Checks: the same 438 SampleSiteCodes in the site and soil files, no duplicates; latitude/longitude, sampling area agree
###   between the site file and the soil file (numbers compared as numbers)
### Units (from data/ER18/ER_2018_NEON_variables.xlsx, the corrected data dictionary; N is total soil nitrogen): bulk density g cm-3; water content vol/vol;
###   microbial biomass C and N, extractable organic C and N, nitrate, ammonium, DIN, DON ug per g dry soil;
###   DNA yield ng per ul; TOC400, ROC, TIC, TOC, TC, N and loss on ignition %; pH unitless
### Usage: Rscript scripts/make_er18_soil_table.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
raw_dir = "data/ER18/raw"
files = c(sites = "NEON_Plots_metadata.csv", soil = "NEON_soil_bgc_master_11.28.2023.csv", loi = "NEON_master.bgc_RS_11.18.2022.csv")
out = "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv"

# read as text; column names made ASCII (the micro sign of "ug" in the 2023 soil file becomes "u")
rd = function(f) {
  x = fread(file.path(repo, raw_dir, f), colClasses = "character", na.strings = c("NA", "", "NaN"), encoding = "Latin-1",
            check.names = FALSE, data.table = FALSE)
  names(x) = trimws(gsub("[^ -~]", "u", names(x)))
  x
}
sites = rd(files[["sites"]]); soil = rd(files[["soil"]]); loi = rd(files[["loi"]])

# ESS-DIVE name = raw column (and file)
columns = c(
  "SampleSiteCode"                   = "soil:SampleSiteCode",
  "IGSN"                             = "sites:IGSN-NEON-soil-2018",
  "Sampling Area"                    = "sites:Sampling.Area",
  "Site Name"                        = "sites:Site_Name",
  "Latitude"                         = "soil:Latitude",
  "Longitude"                        = "soil:Longitude",
  "Soil Bulk Density"                = "soil:Dry.Soil.Bulk.Density",
  "Soil Volumetric Water Content"    = "soil:Soil.Water.Content..vol.vol.",
  "Soil Microbial Biomass C"         = "soil:Microbial.Biomass.C..ug.C.per.gram.soil.",
  "Soil Microbial Biomass N"         = "soil:Microbial.Biomass.N..ug.N.per.gram.soil.",
  "Soil Microbial Biomass C:N"       = "soil:Microbial.Biomass.C.N",
  "Soil DNA Yield"                   = "soil:DNA_Yield..ng.per.ul.",
  "Soil Total Extractable Organic C" = "soil:Total.Extractable.Organic.C..ug.C.per.gram.soil.",
  "Soil Total Extractable N"         = "soil:Total.Extractable.Nitrogen..ug.N.per.gram.soil.",
  "Soil Extractable Nitrate"         = "soil:Extractable.Nitrate..ug.NO3.N.per.gram.soil.",
  "Soil Extractable Ammonium"        = "soil:Extractable.Ammonium..ug.NH4.N.per.gram.soil.",
  "Soil Dissolved Inorganic N"       = "soil:Dissolved.Inorganic.Nitrogen..ug.N.per.gram.soil.",
  "Soil Dissolved Organic N"         = "soil:Dissolved.Organic.Nitrogen..ug.N.per.gram.soil.",
  "Soil pH"                          = "soil:Soil_pH",
  "Soil TOC400"                      = "soil:TOC400",
  "Soil ROC"                         = "soil:ROC",
  "Soil TIC"                         = "soil:TIC",
  "Soil TOC"                         = "soil:TOC",
  "Soil TC"                          = "soil:TC",
  "Soil N"                           = "soil:N",
  "Soil OM loss on ignition"         = "loi:x_LOI")

# sites: the same 438 codes in the site and soil files; rows in soil-file order
codes = soil$SampleSiteCode
stopifnot(!anyNA(codes), !anyDuplicated(codes), !anyDuplicated(sites$SampleSiteCode), setequal(codes, sites$SampleSiteCode),
          !anyDuplicated(loi$SampleSiteCode), all(loi$SampleSiteCode %in% codes))
tabs = list(soil = soil, sites = sites[match(codes, sites$SampleSiteCode), ], loi = loi[match(codes, loi$SampleSiteCode), ])

same = function(a, b) identical(is.na(a), is.na(b)) && all(abs(as.numeric(a) - as.numeric(b)) < 1e-9, na.rm = TRUE)
stopifnot(same(tabs$sites$Latitude, soil$Latitude), same(tabs$sites$Longitude, soil$Longitude),
          identical(tabs$sites$Sampling.Area, soil$Sampling.Area))

res = as.data.frame(lapply(columns, function(x) { p = strsplit(x, ":", fixed = TRUE)[[1]]
  stopifnot(p[2] %in% names(tabs[[p[1]]])); tabs[[p[1]]][[p[2]]] }), check.names = FALSE)
names(res) = names(columns)
stopifnot(!any(vapply(res, function(v) any(grepl("[,\"]", v)), logical(1))))
fwrite(res, file.path(repo, out), na = "NA", quote = FALSE, eol = "\n")

md5 = function(f) unname(tools::md5sum(f))
meta = list(raw_dir = raw_dir, copied_from = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote",
            inputs = lapply(files, function(f) list(file = f, md5 = md5(file.path(repo, raw_dir, f)))),
            columns = as.list(columns), built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_sites = nrow(res), n_sites_with_loi_row = sum(codes %in% loi$SampleSiteCode),
            output = list(file = out, md5 = md5(file.path(repo, out))))
write_json(meta, sub("\\.csv$", ".source.json", file.path(repo, out)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d sites x %d columns (%d sites with an x_LOI row)\nWrote %s\n", nrow(res), ncol(res),
            meta$n_sites_with_loi_row, out))
