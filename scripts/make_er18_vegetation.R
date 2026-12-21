### ER 2018 NEON vegetation: the plant sampled at each soil sampling site and that plant's metadata
### Input:
###   data/ER18/raw/NEON_LeafTraits_master_11.28.2023.csv   one row per site (438) with the sampled plant: Vegetation.Type
###                                           (Meadow, Shrubs, Trees), PlantCode, Genus, Species
###   data/ER18/ER_2018_NEON_plant-metadata.tsv   one row per plant_id (78), built by make_er18_plant_metadata.R from the
###                                           field species list, the field cover records, USDA PLANTS and NCBI Taxonomy;
###                                           its columns and their sources are in ER_2018_NEON_plant-metadata_columns.tsv.
###                                           Run make_er18_plant_metadata.R first.
### Join: each site's plant_id is built from the leaf file as Vegetation.Type:PlantCode:Genus Species, after removing the
###   trailing space of "Artemisia " (3 sites); a missing genus and species give "NA NA" (the non-plant cover codes such as
###   Meadow:Bare:NA NA). Every site's plant_id must be in the plant table, and every plant table row is used.
### Output: data/ER18/ER_2018_NEON_vegetation.csv: one row per site, sorted by SampleSiteCode (the order of the other ER18
###           tables): SampleSiteCode, then all columns of the site's plant from the plant table (plant_id first); values
###           copied as text, missing values written NA. Fields containing a comma (ncbi_lineage does not; notes and a few
###           name lists do) are quoted, as usual in CSV.
###         data/ER18/ER_2018_NEON_vegetation.source.json: inputs and their MD5s, counts
### notes: the plant table's notes are about single sites ("352-ER18: ..."); each is kept only on that site.
### The per-plant counts in the plant table (n_sites, n_sites_taxon, plot_group_sites) count sites over the whole table,
###   so they repeat on every site of that plant.
### Usage: Rscript scripts/make_er18_vegetation.R
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
files = c(leaf = "data/ER18/raw/NEON_LeafTraits_master_11.28.2023.csv", plants = "data/ER18/ER_2018_NEON_plant-metadata.tsv")
out = "data/ER18/ER_2018_NEON_vegetation.csv"

rd = function(f, sep) fread(file.path(repo, f), sep = sep, colClasses = "character", na.strings = c("NA", ""),
                            check.names = FALSE, data.table = FALSE)
leaf = rd(files[["leaf"]], ","); plants = rd(files[["plants"]], "\t")
stopifnot(!anyNA(leaf$SampleSiteCode), !anyDuplicated(leaf$SampleSiteCode), !anyDuplicated(plants$plant_id))
leaf = leaf[order(leaf$SampleSiteCode), ]

genus = trimws(leaf$Genus)
pid = paste0(leaf$Vegetation.Type, ":", leaf$PlantCode, ":", genus, " ", leaf$Species)   # NA pastes as "NA"
missing = setdiff(pid, plants$plant_id)
if (length(missing)) stop("plant_ids not in ", files[["plants"]], ": ", paste(missing, collapse = ", "))
stopifnot(all(plants$plant_id %in% pid))

veg = data.frame(SampleSiteCode = leaf$SampleSiteCode, plants[match(pid, plants$plant_id), ], check.names = FALSE)
# plant-table notes are site notes ("<site>: ..."): keep each only on its own site
veg$notes = ifelse(mapply(function(n, s) !is.na(n) && grepl(paste0(s, ":"), n, fixed = TRUE), veg$notes, veg$SampleSiteCode),
                   veg$notes, NA)
stopifnot(!any(vapply(veg, function(v) any(grepl("\"", v)), logical(1))))
fwrite(veg, file.path(repo, out), na = "NA", quote = "auto", eol = "\n")

md5 = function(f) unname(tools::md5sum(f))
meta = list(inputs = lapply(files, function(f) list(file = f, md5 = md5(file.path(repo, f)))),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_sites = nrow(veg), n_columns = ncol(veg), n_plants = nrow(plants),
            artemisia_genus_fixed = sum(leaf$Genus %in% "Artemisia "),
            output = list(file = out, md5 = md5(file.path(repo, out))))
write_json(meta, sub("\\.csv$", ".source.json", file.path(repo, out)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d sites x %d columns, %d plants\nWrote %s\n", nrow(veg), ncol(veg), nrow(plants), out))
