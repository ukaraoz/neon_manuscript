### ER 2018 NEON plant traits: functional traits of the sampled plants, added by one or more methods
### Workflow: each method is a function that returns trait rows in one long format (one row per taxon x trait):
###   taxon, trait, value, method, source, basis, n_records, detail
### The script runs the requested methods and replaces their rows in the long table (rows of other methods are kept), then
### writes a wide table with one row per plant_id. Trait names are unique across methods, so the wide table has one column
### per trait plus <trait>_basis. Methods:
###   documented   (built) traits from documented external sources, see below
###   (to add)     e.g. measured: species means of the ER18 leaf traits; spectral: from the reference spectra
### Unit: the taxon of ER_2018_NEON_plant-metadata.tsv (the USDA accepted name; plant_ids of one taxon share its traits).
###   Non-plant cover classes (bare soil, litter, other forb) get no traits.
###
### Method "documented":
###   mycorrhizal_type   FungalRoot (Soudzilovskaia et al. 2020, New Phytologist 227:955-966, doi:10.1111/nph.16569):
###                      the GBIF Darwin Core archive "Taxon occurrence data for the FungalRoot database" (dataset
###                      744edc21-8dd2-474e-8a0b-b8c3d56a3c2d, CC BY-NC 4.0), one record per plant species x site
###                      observation with "Mycorrhiza type". Categories: AM; EcM (records "EcM, AM undetermined" and
###                      "EcM, no AM colonization"); EcM-AM (dual, "EcM,AM"); ErM (ericoid); EcM-ErM; AM-ErM; OM
###                      (orchid); NM (non-mycorrhizal); other (incl. "AM-like (non-vascular plants)"). Records
###                      "non-ectomycorrhizal (AM undetermined)" only rule out EcM: they are listed in detail as notEcM
###                      but do not vote, and n_records counts the voting records only. Value = the most frequent category among the records of the taxon,
###                      searched as species (accepted name, its USDA synonyms, the NCBI name and the names tried in the
###                      plant table, as binomials), genus and family; the first level with >= 3 voting records is used
###                      (else the first with any); basis says which; ties are joined with "/". n_records and detail (counts per category) show how well supported the value is.
###                      This species > genus > family majority is our rule, not FungalRoot's published genus list.
###   n_fixing           USDA PLANTS characteristic "Nitrogen Fixation" (None -> no; Low/Medium/High -> yes, level in
###                      detail). Taxa without it: rule (basis "rule"): yes for Fabaceae and for the actinorhizal genera
###                      Alnus, Ceanothus, Cercocarpus, Dryas, Elaeagnus, Myrica, Purshia, Shepherdia; no otherwise.
###   leaf_habit         herbaceous for growth_form Forb/herb or Graminoid (from the plant table); woody plants: USDA
###                      PLANTS "Leaf Retention" (Yes -> evergreen, No -> deciduous); woody plants without it: rule
###                      evergreen for Pinaceae (except Larix) and Cupressaceae; still missing: the value USDA gives all
###                      other taxa of the same genus in this table, if they agree (basis "genus").
###   usda_cn_ratio, usda_growth_rate, usda_lifespan   USDA PLANTS characteristics "C:N Ratio", "Growth Rate", "Lifespan"
###                      as given (Low/Medium/High, Slow/Moderate/Rapid, Short/Moderate/Long); NA where PLANTS has none.
###   USDA PLANTS replies: https://plantsservices.sc.egov.usda.gov/api/PlantProfile?symbol= (accepted taxon: Id, synonyms)
###     and /api/PlantCharacteristics/<Id>; cached in data/ER18/raw/plant_trait_sources/usda/.
###
### Input:  data/ER18/ER_2018_NEON_plant-metadata.tsv (make_er18_plant_metadata.R)
###         data/ER18/raw/plant_trait_sources/fungalroot_gbif/fungalroot_dwca.zip
###           (https://orphans.gbif.org/EE/744edc21-8dd2-474e-8a0b-b8c3d56a3c2d.232.zip, downloaded 2026-12-20)
###         data/ER18/raw/plant_trait_sources/usda/ (cached replies; fetched when missing or with --refresh)
### Output: data/ER18/ER_2018_NEON_plant-traits_long.tsv   taxon x trait rows of all methods run so far
###         data/ER18/ER_2018_NEON_plant-traits.tsv        one row per plant_id: plant_id, taxon, then per trait the value
###                                                        and <trait>_basis (species/genus/family/usda/rule/growth_form)
###         data/ER18/ER_2018_NEON_plant-traits.source.json   inputs, MD5s, methods run, counts
### Usage: Rscript scripts/make_er18_plant_traits.R [--methods=documented] [--refresh]
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
args = commandArgs(TRUE)
refresh = "--refresh" %in% args
run = if (any(grepl("^--methods=", args))) strsplit(sub("^--methods=", "", grep("^--methods=", args, value = TRUE)[1]), ",")[[1]] else "documented"
src_dir = file.path(repo, "data/ER18/raw/plant_trait_sources")
plant_file = "data/ER18/ER_2018_NEON_plant-metadata.tsv"
fungalroot_zip = file.path(src_dir, "fungalroot_gbif/fungalroot_dwca.zip")
out_long = "data/ER18/ER_2018_NEON_plant-traits_long.tsv"
out_wide = "data/ER18/ER_2018_NEON_plant-traits.tsv"

plants = fread(file.path(repo, plant_file), colClasses = "character", na.strings = "NA", data.table = FALSE)
taxa = unique(plants[!is.na(plants$usda_accepted_name),
                     c("taxon", "usda_symbol", "usda_rank", "names_tried", "ncbi_name", "ncbi_family", "usda_family", "growth_form")])
stopifnot(!anyDuplicated(taxa$taxon))
binom = function(x) { w = strsplit(trimws(x), "\\s+")[[1]]; if (length(w) >= 2 && !grepl("^[x×]", w[2])) tolower(paste(w[1:2], collapse = " ")) else NA_character_ }
genus_of = function(x) sub(" .*", "", x)
rows = function(taxon, trait, value, method, source, basis, n_records = NA_integer_, detail = NA_character_)
  data.frame(taxon, trait, value, method, source, basis, n_records, detail)

## ---------- USDA PLANTS (cached) ----------
usda_dir = file.path(src_dir, "usda"); dir.create(usda_dir, showWarnings = FALSE, recursive = TRUE)
usda_get = function(file, url) {
  f = file.path(usda_dir, file)
  if (refresh || !file.exists(f)) { Sys.sleep(0.3); curl::curl_download(url, f, quiet = TRUE) }
  fromJSON(f, simplifyVector = FALSE)
}
usda_profile = function(symbol) usda_get(paste0("profile_", symbol, ".json"),
                                         paste0("https://plantsservices.sc.egov.usda.gov/api/PlantProfile?symbol=", symbol))
usda_chars = function(id) {
  x = usda_get(paste0("characteristics_", id, ".json"), paste0("https://plantsservices.sc.egov.usda.gov/api/PlantCharacteristics/", id))
  setNames(vapply(x, function(e) e$PlantCharacteristicValue, ""), vapply(x, function(e) e$PlantCharacteristicName, ""))
}
strip = function(s) trimws(gsub("\\s+", " ", gsub("<[^>]+>", "", s)))

## ---------- method: documented ----------
method_documented = function() {
  # FungalRoot records: plant name and mycorrhizal type
  occ = fread(cmd = paste("unzip -p", shQuote(fungalroot_zip), "occurrences.csv"),
              select = c("ID", "scientificName", "family", "genus"), data.table = FALSE)
  mea = fread(cmd = paste("unzip -p", shQuote(fungalroot_zip), "measurements.csv"), data.table = FALSE)
  names(mea) = c("ID", "type", "value")
  mt = mea[mea$type == "Mycorrhiza type", c("ID", "value")]
  cat_map = c("AM" = "AM", "EcM, AM undetermined" = "EcM", "EcM, no AM colonization" = "EcM", "EcM,AM" = "EcM-AM",
              "ErM" = "ErM", "ErM,EcM" = "EcM-ErM", "ErM,AM" = "AM-ErM", "OM" = "OM", "non-mycorrhizal" = "NM",
              "Other" = "other", "AM-like (non-vascular plants)" = "other",
              "non-ectomycorrhizal (AM undetermined)" = "notEcM")   # only rules out EcM: counted, not voted
  unknown = setdiff(unique(mt$value), names(cat_map))
  if (length(unknown)) stop("FungalRoot mycorrhiza types not mapped: ", paste(unknown, collapse = ", "))
  fr = merge(occ, data.frame(ID = mt$ID, myc = cat_map[mt$value]), by = "ID")
  fr$binomial = vapply(fr$scientificName, binom, "")
  majority = function(v) { t = sort(table(v), decreasing = TRUE); tv = t[names(t) != "notEcM"]
    top = if (length(tv)) names(tv)[tv == tv[1]] else character(0)
    list(value = if (length(top)) paste(sort(top), collapse = "/") else NA_character_, n = sum(tv),
         detail = paste0(names(t), " ", t, collapse = ", ")) }
  fr_src = "FungalRoot (Soudzilovskaia et al. 2020), GBIF dataset 744edc21-8dd2-474e-8a0b-b8c3d56a3c2d"
  usda_src = "USDA PLANTS characteristics"
  min_records = 3                                     # voting records needed to accept a level
  actinorhizal = c("Alnus", "Ceanothus", "Cercocarpus", "Dryas", "Elaeagnus", "Myrica", "Purshia", "Shepherdia")
  out = list()
  for (i in seq_len(nrow(taxa))) {
    t = taxa[i, ]
    prof = usda_profile(t$usda_symbol)
    syn = vapply(prof$Synonyms %||% list(), function(s) strip(s$ScientificName %||% ""), "")
    # mycorrhizal type: species > genus > family
    names_sp = unique(na.omit(c(vapply(c(t$taxon, t$ncbi_name, syn, strsplit(t$names_tried %||% "", " \\| ")[[1]]),
                                       function(x) if (is.na(x) || !nzchar(x)) NA_character_ else binom(x), ""))))
    levels = list(species = fr[fr$binomial %in% names_sp, ],
                  genus = fr[fr$genus %in% unique(genus_of(c(t$taxon, t$ncbi_name))), ],
                  family = fr[fr$family %in% unique(na.omit(c(t$ncbi_family, t$usda_family))), ])
    nvote = vapply(levels, function(h) sum(h$myc != "notEcM"), integer(1))
    basis = if (any(nvote >= min_records)) names(nvote)[nvote >= min_records][1] else if (any(nvote > 0)) names(nvote)[nvote > 0][1] else "none"
    hit = if (basis == "none") fr[0, ] else levels[[basis]]
    if (nrow(hit)) { m = majority(hit$myc)
      out[[length(out) + 1]] = rows(t$taxon, "mycorrhizal_type", m$value, "documented", fr_src, basis, m$n, m$detail) }
    else out[[length(out) + 1]] = rows(t$taxon, "mycorrhizal_type", NA, "documented", fr_src, "none", 0L)
    # USDA characteristics (species/variety level only)
    ch = if (!is.null(prof$Id) && t$usda_rank != "Genus") usda_chars(prof$Id) else character(0)
    nf = ch["Nitrogen Fixation"]
    if (!is.na(nf)) out[[length(out) + 1]] = rows(t$taxon, "n_fixing", ifelse(nf == "None", "no", "yes"), "documented",
                                                  usda_src, "usda", detail = paste("Nitrogen Fixation:", nf))
    else { fam = c(t$ncbi_family, t$usda_family); g = genus_of(t$taxon)
      out[[length(out) + 1]] = rows(t$taxon, "n_fixing", ifelse("Fabaceae" %in% fam || g %in% actinorhizal, "yes", "no"),
                                    "documented", "rule: Fabaceae and actinorhizal genera fix N", "rule") }
    lr = ch["Leaf Retention"]
    if (t$growth_form %in% c("Forb/herb", "Graminoid"))
      out[[length(out) + 1]] = rows(t$taxon, "leaf_habit", "herbaceous", "documented", "plant table growth_form (USDA growth habit)", "growth_form")
    else if (!is.na(lr))
      out[[length(out) + 1]] = rows(t$taxon, "leaf_habit", ifelse(lr == "Yes", "evergreen", "deciduous"), "documented",
                                    usda_src, "usda", detail = paste("Leaf Retention:", lr))
    else { ever = (t$ncbi_family %in% c("Pinaceae", "Cupressaceae")) && genus_of(t$taxon) != "Larix"
      out[[length(out) + 1]] = rows(t$taxon, "leaf_habit", if (ever) "evergreen" else NA, "documented",
                                    "rule: Pinaceae (not Larix) and Cupressaceae are evergreen", if (ever) "rule" else "none") }
    for (k in c(usda_cn_ratio = "C:N Ratio", usda_growth_rate = "Growth Rate", usda_lifespan = "Lifespan")) {
      v = ch[k]; tr = names(which(c(usda_cn_ratio = "C:N Ratio", usda_growth_rate = "Growth Rate", usda_lifespan = "Lifespan") == k))
      out[[length(out) + 1]] = rows(t$taxon, tr, if (is.na(v)) NA else unname(v), "documented", usda_src, if (is.na(v)) "none" else "usda")
    }
  }
  res = do.call(rbind, out)
  # woody taxa still without leaf_habit: the value USDA gives all other taxa of the genus in this table, if they agree
  lh = res[res$trait == "leaf_habit", ]
  for (k in which(is.na(lh$value))) {
    g = genus_of(lh$taxon[k]); sib = lh[genus_of(lh$taxon) == g & lh$basis == "usda", ]
    if (nrow(sib) && length(unique(sib$value)) == 1) {
      j = which(res$trait == "leaf_habit" & res$taxon == lh$taxon[k])
      res$value[j] = sib$value[1]; res$basis[j] = "genus"; res$source[j] = usda_src
      res$detail[j] = paste("USDA Leaf Retention of", paste(sib$taxon, collapse = ", "))
    }
  }
  res
}
`%||%` = function(a, b) if (is.null(a)) b else a

methods = list(documented = method_documented)
bad = setdiff(run, names(methods)); if (length(bad)) stop("unknown method(s): ", paste(bad, collapse = ", "))

## ---------- long table: replace the rows of the methods run ----------
new = do.call(rbind, lapply(run, function(m) methods[[m]]()))
f_long = file.path(repo, out_long)
old = if (file.exists(f_long)) fread(f_long, colClasses = "character", na.strings = "NA", data.table = FALSE) else NULL
long = rbind(if (!is.null(old)) old[!old$method %in% run, names(new)] else NULL, data.frame(lapply(new, as.character)))
stopifnot(!anyDuplicated(long[c("taxon", "trait")]))                 # trait names are unique across methods
long = long[order(long$taxon, long$trait), ]
stopifnot(!any(vapply(long, function(v) any(grepl("\t", v)), logical(1))))
fwrite(long, f_long, sep = "\t", na = "NA", quote = FALSE, eol = "\n")

## ---------- wide table: one row per plant_id ----------
traits = unique(long$trait)
wide = plants[, c("plant_id", "taxon")]
for (tr in traits) {
  s = long[long$trait == tr, ]
  wide[[tr]] = s$value[match(wide$taxon, s$taxon)]
  wide[[paste0(tr, "_basis")]] = s$basis[match(wide$taxon, s$taxon)]
}
fwrite(wide, file.path(repo, out_wide), sep = "\t", na = "NA", quote = FALSE, eol = "\n")

md5 = function(f) unname(tools::md5sum(f))
meta = list(methods_run = run, methods_in_table = sort(unique(long$method)),
            inputs = list(plant_metadata = list(file = plant_file, md5 = md5(file.path(repo, plant_file))),
                          fungalroot = list(file = sub(paste0(repo, "/"), "", fungalroot_zip), md5 = md5(fungalroot_zip),
                                            url = "https://orphans.gbif.org/EE/744edc21-8dd2-474e-8a0b-b8c3d56a3c2d.232.zip",
                                            license = "CC BY-NC 4.0", citation = "Soudzilovskaia NA et al. (2020) FungalRoot: global online database of plant mycorrhizal associations. New Phytologist 227:955-966. doi:10.1111/nph.16569"),
                          usda_cache = "data/ER18/raw/plant_trait_sources/usda"),
            built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_taxa = length(unique(long$taxon)), n_plant_ids = nrow(wide),
            basis_counts = lapply(split(long$basis, long$trait), function(b) as.list(table(b))))
write_json(meta, file.path(repo, sub("\\.tsv$", ".source.json", out_wide)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("methods run: %s; %d taxa x %d traits\nWrote %s\nWrote %s\n", paste(run, collapse = ","),
            length(unique(long$taxon)), length(traits), out_long, out_wide))
