### Importer for the NEON AOP hyperspectral reference pixels of the ER 2018 sampling sites
### File: data/ER18/raw/neon_classes_reference_hyper_lidar.csv (kept as received; 3,932 pixels x 325 columns)
### Only two kinds of columns are read and treated as data:
###   SampleSiteCode        the site the pixel belongs to (711 sites; 427 of them are among the 438 ER18 soil/leaf sites,
###                         the other 284 are extra reference sites, 439-ER18 and up)
###   w_<nm>_<decimals>     reflectance in 314 bands, 473.81 to 2486.64 nm (about 5 nm apart; water-absorption bands
###                         1350-1535 and 1806-2076 nm already removed); values as in the file: reflectance
###                         x 10,000 (NEON convention, e.g. 484 = 4.84%), with some negative values down to -1000;
###                         no rescaling or clipping is done here
### All other columns (ID, NEON_id, Easting, Northing, Genus, Species, PFT, Class_PFT, Class_genus, chm_2018) are dropped:
###   they are not a source of truth here. Plant identity, vegetation type and site location come from the ER18 tables
###   (ER_2018_NEON_vegetation.csv, ER_2018_NEON_plant-metadata.tsv, ER_2018_NEON_soil-physical-chemical-measurements.csv).
### Returned: a data.frame, one row per pixel in file order: SampleSiteCode, pixel (1..n within the site, in file order),
###   then the 314 bands with their original names. attr(x, "wavelength_nm") gives the band centres in nm.
### Usage:  source("scripts/read_er18_spectra.R"); spec = read_er18_spectra()
###         read_er18_spectra(er18_only = TRUE)   # only pixels of the 427 sites in the ER18 tables (3,461 pixels)
read_er18_spectra = function(repo = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript",
                             file = "data/ER18/raw/neon_classes_reference_hyper_lidar.csv", er18_only = FALSE) {
  f = file.path(repo, file)
  hdr = names(data.table::fread(f, nrows = 0))
  bands = grep("^w_[0-9]+(_[0-9]+)?$", hdr, value = TRUE)
  stopifnot("SampleSiteCode" %in% hdr, length(bands) == 314)
  x = data.table::fread(f, select = c("SampleSiteCode", bands), colClasses = list(character = "SampleSiteCode"),
                        data.table = FALSE)
  stopifnot(!anyNA(x$SampleSiteCode), all(vapply(x[bands], is.numeric, logical(1))))
  x = data.frame(SampleSiteCode = x$SampleSiteCode, pixel = ave(seq_len(nrow(x)), x$SampleSiteCode, FUN = seq_along),
                 x[bands], check.names = FALSE)
  if (er18_only) {
    sites = data.table::fread(file.path(repo, "data/ER18/ER_2018_NEON_soil-physical-chemical-measurements.csv"),
                              select = "SampleSiteCode", data.table = FALSE)[[1]]
    x = x[x$SampleSiteCode %in% sites, ]
    rownames(x) = NULL
  }
  attr(x, "wavelength_nm") = as.numeric(sub("_", ".", sub("^w_", "", bands)))
  x
}
