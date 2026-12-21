### ER 2018 NEON variable dictionary, corrected
### Input:  /Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/biogeo-remote-variables.xlsx (outside this repo; the
###           script stops unless its MD5 is 284dcfc9597f92e6de1a36f43ac4567a, the version corrected here). The corrected
###           ER_2018_NEON_variables.xlsx/.tsv are the dictionary of record: no copy of the uncorrected file is kept in the
###           repo, so this script documents the correction and reruns only where that file exists. Sheet Sheet1, one row
###           per variable, columns
###           variable-original, -keep, -new, -display, -unit, -long, -short, -source, -class, -order, -order-orig,
###           -description, -notes)
### Output: data/ER18/ER_2018_NEON_variables.xlsx   the same workbook with only the cells below changed (the sheet XML
###                                                  is edited in place, so styles, widths and highlights are kept)
###         data/ER18/ER_2018_NEON_variables.tsv    the same content as tab-separated text, for diffs (line breaks
###                                                  inside a cell written as \n)
###         data/ER18/ER_2018_NEON_variables.source.json   input MD5, the changes made
### Changes (each is also written into variable-notes, appended to any note already there, prefixed "2026-12-20:"):
###   units filled in or corrected from the data in data/ER18/raw/ (see `fixes`); display names that carry a unit are
###   updated to match, and display names whose bracketed unit differed from variable-unit are made to match;
###   ROC renamed residual oxidizable carbon (description and long name); descriptions written for the kept variables
###   that had none (`descriptions`); soil variable classes regrouped (`soil_class`); a new last column, variable-derived,
###   gives the formula of the 8 variables computed from others (`derived`); notes on duplicate variables, on variables
###   missing from the raw files, on the land-cover map codes, and on
###   implausible values in the data (the data themselves are not changed here).
### Usage: Rscript scripts/make_er18_variables.R
suppressPackageStartupMessages({ library(jsonlite) })   # also uses readxl and xml2; the zip command

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
inp = "/Users/ukaraoz/Work/EastRiver/synthesis/data/biogeo_remote/biogeo-remote-variables.xlsx"
inp_md5 = "284dcfc9597f92e6de1a36f43ac4567a"
if (!file.exists(inp)) stop("uncorrected dictionary not found: ", inp, " (the corrected files in data/ER18 are the record)")
if (unname(tools::md5sum(inp)) != inp_md5) stop(inp, " is not the version this script corrects (MD5 differs)")
out = "data/ER18/ER_2018_NEON_variables.xlsx"
stamp = "2026-12-20"

# variable -> list(unit = new unit (NA_character_ = clear), display = new display name, note = text for variable-notes)
fixes = list(
  Lidar_Srad = list(unit = "Wh.m-2", display = "LiDAR Solar Radiation (Wh.m-2)",
    note = "unit was kW.m-2; values 170,700-1,250,000 cannot be an irradiance in kW m-2 (peak about 1 kW m-2): they are an insolation total over a period, Wh m-2 (period not documented)"),
  Spectr_LWC = list(unit = NA_character_,
    note = "unit was %; values 173-5,260 are not a percentage (probably canopy water content, e.g. g m-2, or a scaled value); unit unknown until the product documentation is found"),
  CN = list(unit = "molar ratio",
    note = "unit added: CN = (Leaf_C_weight_percent / Leaf_N_weight_percent) x 14/12 at every site, i.e. a molar C:N, like Spectr_CN"),
  d15N = list(unit = "permil", display = "Leaf d15N (permil)", note = "unit added: delta 15N in per mil (values -4.6 to 6.0)"),
  d13C = list(unit = "permil", display = "Leaf d13C (permil)", note = "unit added: delta 13C in per mil (values -28.9 to -23.1)"),
  FractionalCover = list(unit = "%", display = "Plant Fractional Cover (%)", note = "unit added: percent cover of the sampled plant (20-100)"),
  Lidar_Elevation = list(unit = "m", display = "LiDAR Elevation (m)", note = "unit added: metres above sea level (2,726-3,506; matches Elevation)"),
  Lidar_chm_mosaic = list(unit = "m", display = "LiDAR Canopy Height Model Mosaic (m)", note = "unit added: canopy height in metres (0-28.3)"),
  Lidar_Aspect_x5 = list(unit = "degree", display = "LiDAR Aspect x5 (degree)", note = "unit added: degrees from north (1-358)"),
  Lidar_Aspect_x9 = list(unit = "degree", display = "LiDAR Aspect x9 (degree)", note = "unit added: degrees from north (1-353)"),
  Lidar_FlowAcc_x5 = list(unit = "cells", display = "LiDAR Flow Accumulation x5 (cells)",
    note = "unit added: number of upslope cells; identical to Lidar_UPslope_x5 at every site (duplicate variable)"),
  Lidar_FlowAcc_x9 = list(unit = "cells", display = "LiDAR Flow Accumulation x9 (cells)",
    note = "unit added: number of upslope cells; identical to Lidar_UPslope_x9 at every site (duplicate variable)"),
  Lidar_UPslope_x5 = list(unit = "cells", display = "LiDAR UPslope x5 (cells)",
    note = "identical to Lidar_FlowAcc_x5 at every site: not a separate variable"),
  Lidar_UPslope_x9 = list(unit = "cells", display = "LiDAR Upslope x9 (cells)",
    note = "identical to Lidar_FlowAcc_x9 at every site: not a separate variable"),
  Spectr_LC_map = list(
    note = "class codes of the classified vegetation map: 41-73 are the Class_genus codes of neon_classes_reference_hyper_lidar.csv (e.g. 41 aspen, 46 Engelmann spruce, 51 willow, 60 meadow); 0 and 30 are not in that file (probably no class and non-vegetation)"),
  Sensitivity = list(note = "not in the ER18 raw files (NEON_RS_master, NEON_soil_bgc_master, NEON_LeafTraits_master); source to be found"),
  Soil_Cluster = list(note = "not in the ER18 raw files; source to be found"),
  Watershed_FunZone = list(note = "not in the ER18 raw files; source to be found"),
  Soil.Water.Content..vol.vol. = list(note = "data check: negative at 2 sites and above 1 vol/vol at 1 site (physically impossible); values left unchanged"),
  Microbial.Biomass.C.N = list(unit = "mass ratio",
    note = "unit added: = microbial biomass C / microbial biomass N (ug/ug) at every site, i.e. a mass ratio, unlike leaf CN and Spectr_CN (molar); data check: below 2 at 14 sites (down to 0.26; typical 3-15), probably low or failed biomass C; values left unchanged"),
  N = list(note = "total soil nitrogen (read.me_biogeochem.txt wrongly calls it total soil carbon)"),
  # display names whose bracketed unit did not match variable-unit
  Latitude = list(display = "Latitude (degree)", note = "display unit (deg) changed to match variable-unit"),
  Longitude = list(display = "Longitude (degree)", note = "display unit (deg) changed to match variable-unit"),
  Leaf_N_weight_percent = list(display = "Leaf N (% weight)", note = "display unit (%) changed to match variable-unit"),
  Leaf_C_weight_percent = list(display = "Leaf C (% weight)", note = "display unit (%) changed to match variable-unit"),
  Spectr_C = list(display = "Spectral C (% weight)", note = "display unit added, as for Leaf C"),
  Spectr_N_leaf = list(display = "Spectral Leaf N (% weight)", note = "display unit added, as for Leaf N"))

# ROC: the TOC400 / ROC / TIC900 fractions are those of the DIN 19539 temperature-ramp method (Elementar soliTOC), where
# ROC is residual oxidisable carbon (burnt at 400-600 C), not "reactive organic carbon"
fixes$ROC = list(long = "Soil Residual Oxidizable Carbon", description = "Residual Oxidizable Carbon; percent",
  note = "was 'Reactive Organic Carbon': in the DIN 19539 temperature-ramp method that gives TOC400, ROC and TIC (Elementar soliTOC), ROC is the residual oxidizable carbon, burnt between 400 and 600 C; TOC = TOC400 + ROC in these data (to rounding, within 0.001)")

# descriptions for kept variables that had none (style of the existing ones: lower case, "; unit" at the end)
descriptions = c(
  Lidar_Curv_x5 = "terrain curvature from the LiDAR digital terrain model, 5 x 5 cell window (positive convex, negative concave); unit not documented",
  Lidar_Curv_x9 = "terrain curvature from the LiDAR digital terrain model, 9 x 9 cell window (positive convex, negative concave); unit not documented",
  Lidar_Elevation = "ground elevation from the LiDAR digital terrain model; meters above sea level",
  Lidar_FlowAcc_x5 = "flow accumulation: number of upslope cells that drain through the cell, 5 x 5 cell window; cells",
  Lidar_FlowAcc_x9 = "flow accumulation: number of upslope cells that drain through the cell, 9 x 9 cell window; cells",
  Lidar_SlopeDeg_x5 = "terrain slope from the LiDAR digital terrain model, 5 x 5 cell window; degrees",
  Lidar_SlopeDeg_x9 = "terrain slope from the LiDAR digital terrain model, 9 x 9 cell window; degrees",
  Lidar_TPI_x5 = "topographic position index: elevation of the cell minus the mean elevation around it, 5 x 5 cell window (positive ridges, negative hollows); unit not documented",
  Lidar_TPI_x9 = "topographic position index: elevation of the cell minus the mean elevation around it, 9 x 9 cell window (positive ridges, negative hollows); unit not documented",
  Lidar_UPslope_x5 = "upslope contributing area, 5 x 5 cell window; cells (identical to Lidar_FlowAcc_x5 in these data)",
  Lidar_UPslope_x9 = "upslope contributing area, 9 x 9 cell window; cells (identical to Lidar_FlowAcc_x9 in these data)",
  PlantCode = "field code of the dominant plant at the site, the plant sampled for leaf traits (CoverCode of the field survey species list)",
  FractionalCover = "cover of the dominant plant (PlantCode) in the sampled plot; percent",
  Genus = "genus of the dominant plant sampled at the site",
  Family = "family of the dominant plant sampled at the site",
  Species = "species epithet of the dominant plant sampled at the site",
  d15N = "leaf nitrogen stable isotope ratio, delta 15N relative to atmospheric N2; per mil",
  d13C = "leaf carbon stable isotope ratio, delta 13C relative to VPDB; per mil",
  Leaf_N_weight_percent = "leaf nitrogen content of the dominant plant; percent of dry weight",
  Leaf_C_weight_percent = "leaf carbon content of the dominant plant; percent of dry weight",
  Lidar_chm_mosaic = "vegetation canopy height from the 2018 LiDAR canopy height model mosaic; meters",
  Spectr_C = "canopy leaf carbon content estimated from 2018 NEON AOP imaging spectroscopy; percent of dry weight",
  Spectr_CN = "canopy leaf carbon to nitrogen ratio estimated from imaging spectroscopy; molar ratio",
  Spectr_LC_map = "vegetation class from the classified hyperspectral and LiDAR map; class codes as Class_genus in neon_classes_reference_hyper_lidar.csv",
  Spectr_LMA = "canopy leaf mass per area estimated from imaging spectroscopy; grams per square meter (g m-2)",
  Spectr_LWC = "canopy leaf water content estimated from imaging spectroscopy; unit not documented (not percent, see notes)",
  Spectr_NDNI = "normalized difference nitrogen index from the reflectance spectrum (1510 and 1680 nm bands); unitless",
  Spectr_NDVI = "normalized difference vegetation index from the reflectance spectrum (near-infrared and red bands); unitless",
  Spectr_N_leaf = "canopy leaf nitrogen content estimated from imaging spectroscopy; percent of dry weight",
  Spectr_RENDVI = "red edge normalized difference vegetation index from the reflectance spectrum; unitless (values are mostly negative, so its band order is not the usual (R750 - R705) / (R750 + R705); formula not documented)",
  Soil_Cluster = "soil cluster of the site; method and source not documented (not in the ER18 raw files)",
  Watershed_FunZone = "watershed functional zone of the site; method and source not documented (not in the ER18 raw files)")
for (v in names(descriptions)) {
  if (is.null(fixes[[v]])) fixes[[v]] = list(note = "description added")
  else fixes[[v]]$note = paste0(fixes[[v]]$note, "; description added")
  fixes[[v]]$description = unname(descriptions[v])
}

# soil variable classes (all source "biogeochemical"): the original physical / biological / geochemical put loss on
# ignition under biological and mixed the small extractable C and N pools (ug/g, fast turnover) with the bulk soil C
# and N stocks (%) under "geochemical"
soil_class = list(
  "soil physical" = c("Dry.Soil.Bulk.Density", "Soil.Water.Content..vol.vol."),
  "soil microbial" = c("Microbial.Biomass.C..ug.C.per.gram.soil.", "Microbial.Biomass.N..ug.N.per.gram.soil.",
                       "Microbial.Biomass.C.N", "DNA_Yield..ng.per.ul."),
  "extractable C and N" = c("Total.Extractable.Organic.C..ug.C.per.gram.soil.", "Total.Extractable.Nitrogen..ug.N.per.gram.soil.",
                            "Extractable.Nitrate..ug.NO3.N.per.gram.soil.", "Extractable.Ammonium..ug.NH4.N.per.gram.soil.",
                            "Dissolved.Inorganic.Nitrogen..ug.N.per.gram.soil.", "Dissolved.Organic.Nitrogen..ug.N.per.gram.soil."),
  "soil organic matter, C and N" = c("TOC400", "ROC", "TIC", "TOC", "TC", "N", "x_LOI"),
  "soil acidity" = "Soil_pH")
for (cl in names(soil_class)) for (v in soil_class[[cl]]) {
  why = paste0("class set to '", cl, "' (soil variables regrouped: physical, microbial, extractable C and N pools, ",
               "bulk organic matter C and N stocks, acidity)")
  if (is.null(fixes[[v]])) fixes[[v]] = list(note = why) else fixes[[v]]$note = paste0(fixes[[v]]$note, "; ", why)
  fixes[[v]]$class = cl
}

x = as.data.frame(readxl::read_excel(inp, col_types = "text"), check.names = FALSE)
key = gsub("[^ -~]", "u", x[["variable-original"]])   # the micro sign in some names, as in the raw-file readers
miss = setdiff(names(fixes), key); if (length(miss)) stop("variables not in the dictionary: ", paste(miss, collapse = ", "))
log = list(); edits = list()                           # edits: sheet row, column name, new value (NA = empty the cell)
for (v in names(fixes)) {
  i = match(v, key); f = fixes[[v]]; r = i + 1                    # +1: header row
  old = list(unit = x[["variable-unit"]][i], display = x[["variable-display"]][i], notes = x[["variable-notes"]][i])
  if ("unit" %in% names(f)) { x[["variable-unit"]][i] = f$unit; edits[[length(edits) + 1]] = list(r, "variable-unit", f$unit) }
  if (!is.null(f$display)) { x[["variable-display"]][i] = f$display; edits[[length(edits) + 1]] = list(r, "variable-display", f$display) }
  for (fld in c("long", "description", "class")) if (!is.null(f[[fld]])) {
    k = paste0("variable-", fld); old[[fld]] = x[[k]][i]
    if (fld == "description" && v %in% names(descriptions) && !is.na(x[[k]][i])) stop(v, " already has a description")
    x[[k]][i] = f[[fld]]; edits[[length(edits) + 1]] = list(r, k, f[[fld]]) }
  note = paste0(stamp, ": ", f$note)
  x[["variable-notes"]][i] = if (is.na(old$notes) || !nzchar(old$notes)) note else paste(old$notes, note, sep = " | ")
  edits[[length(edits) + 1]] = list(r, "variable-notes", x[["variable-notes"]][i])
  log[[v]] = list(old = old, new = list(unit = x[["variable-unit"]][i], display = x[["variable-display"]][i],
                                         long = x[["variable-long"]][i], description = x[["variable-description"]][i],
                                         class = x[["variable-class"]][i]), note = note)
}

# new column variable-derived: how a variable is computed from others (checked in the raw data: exact, or to the
# rounding of the inputs, at every site with values); empty for measured variables
derived = c(
  "Dissolved.Inorganic.Nitrogen..ug.N.per.gram.soil." = "= Soil Extractable Nitrate + Soil Extractable Ammonium (exact at all 428 sites)",
  "Dissolved.Organic.Nitrogen..ug.N.per.gram.soil." = "= Soil Total Extractable N - Soil Dissolved Inorganic N (exact at all 428 sites)",
  "Microbial.Biomass.C.N" = "= Soil Microbial Biomass C / Soil Microbial Biomass N, mass ratio (all 428 sites, to 0.005)",
  "TOC" = "= Soil TOC400 + Soil ROC (all 427 sites, to 0.001)",
  "TC" = "= Soil TOC + Soil TIC (all 427 sites, to 0.001)",
  "CN" = "= Leaf C / Leaf N x 14/12, molar ratio (all 434 sites, to 0.05 %)",
  "Lidar_UPslope_x5" = "= Lidar_FlowAcc_x5 (identical at all 427 sites)",
  "Lidar_UPslope_x9" = "= Lidar_FlowAcc_x9 (identical at all 427 sites)")
stopifnot(all(names(derived) %in% key), !"variable-derived" %in% names(x))
x[["variable-derived"]] = NA_character_; x[["variable-derived"]][match(names(derived), key)] = unname(derived)
edits[[length(edits) + 1]] = list(1, "variable-derived", "variable-derived")
for (v in names(derived)) edits[[length(edits) + 1]] = list(match(v, key) + 1, "variable-derived", unname(derived[v]))

# Write the workbook by editing only the changed cells in its sheet XML: a spreadsheet library would rewrite styles and
# drop row formats (openxlsx did: it moved fills and dropped row styles). Every other part of the file is copied as is.
# A changed cell keeps its style and gets an inline string; a new cell takes its row's style, as Excel does.
tmp = tempfile("xlsx"); dir.create(tmp); utils::unzip(inp, files = "xl/worksheets/sheet1.xml", exdir = tmp)
sheet_xml = file.path(tmp, "xl/worksheets/sheet1.xml")
doc = xml2::read_xml(sheet_xml); ns = xml2::xml_ns_rename(xml2::xml_ns(doc), d1 = "m")
colnum = function(ref) { l = utf8ToInt(sub("[0-9]+$", "", ref)) - 64L; sum(l * 26L^rev(seq_along(l) - 1L)) }
for (e in edits) {
  r = e[[1]]; ref = paste0(LETTERS[match(e[[2]], names(x))], r); val = e[[3]]
  row = xml2::xml_find_first(doc, sprintf("//m:sheetData/m:row[@r='%d']", r), ns); stopifnot(!inherits(row, "xml_missing"))
  cell = xml2::xml_find_first(row, sprintf("m:c[@r='%s']", ref), ns)
  if (inherits(cell, "xml_missing")) {
    if (is.na(val)) next
    after = Filter(function(c) colnum(xml2::xml_attr(c, "r")) < colnum(ref), xml2::xml_find_all(row, "m:c", ns))
    cell = if (length(after)) xml2::xml_add_sibling(after[[length(after)]], "c", .where = "after")
           else xml2::xml_add_child(row, "c", .where = 0)
    xml2::xml_set_attr(cell, "r", ref)
    if (identical(xml2::xml_attr(row, "customFormat"), "1")) xml2::xml_set_attr(cell, "s", xml2::xml_attr(row, "s"))
  }
  for (k in xml2::xml_children(cell)) xml2::xml_remove(k)
  if (is.na(val)) { xml2::xml_set_attr(cell, "t", NULL); next }
  xml2::xml_set_attr(cell, "t", "inlineStr")
  t = xml2::xml_add_child(xml2::xml_add_child(cell, "is"), "t", val); xml2::xml_set_attr(t, "xml:space", "preserve")
}
last_col = LETTERS[ncol(x)]                                   # widen the sheet's dimension and filter to the new column
for (node in c("//m:dimension", "//m:autoFilter")) { nd = xml2::xml_find_first(doc, node, ns)
  if (!inherits(nd, "xml_missing")) xml2::xml_set_attr(nd, "ref", sub(":[A-Z]+([0-9]+)$", paste0(":", last_col, "\\1"), xml2::xml_attr(nd, "ref"))) }
for (rw in xml2::xml_find_all(doc, "//m:sheetData/m:row[@spans]", ns)) {        # row span hints include the new column
  sp = as.integer(strsplit(xml2::xml_attr(rw, "spans"), ":")[[1]])
  if (sp[2] < ncol(x)) xml2::xml_set_attr(rw, "spans", paste0(sp[1], ":", ncol(x))) }
xml2::write_xml(doc, sheet_xml, options = "as_xml")
invisible(file.copy(inp, file.path(repo, out), overwrite = TRUE))
owd = setwd(tmp); st = system2("zip", c("-q", shQuote(file.path(repo, out)), "xl/worksheets/sheet1.xml")); setwd(owd)
stopifnot(st == 0); unlink(tmp, recursive = TRUE)
chk = as.data.frame(readxl::read_excel(file.path(repo, out), col_types = "text"), check.names = FALSE)
if (!identical(chk, x)) stop("the written workbook does not read back as intended")

# TSV: one line per variable; line breaks inside a cell are written as the two characters \n
flat = x; for (j in names(flat)) flat[[j]] = gsub("\r?\n", "\\\\n", flat[[j]])
stopifnot(!any(sapply(flat, function(v) any(grepl("\t", v)))))
write.table(flat, file.path(repo, sub("\\.xlsx$", ".tsv", out)), sep = "\t", quote = FALSE, row.names = FALSE, na = "",
            fileEncoding = "UTF-8")

meta = list(input = list(file = inp, md5 = unname(tools::md5sum(inp))), changes = log, derived = as.list(derived),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"))
write_json(meta, file.path(repo, sub("\\.xlsx$", ".source.json", out)), auto_unbox = TRUE, pretty = TRUE, na = "null")
cat(sprintf("%d variables changed\nWrote %s\n", length(fixes), out))
