### ER 2018 NEON plant metadata: one row per sampled plant (plant_id), rebuilt from field records and public taxonomic
### databases. It replaces the hand-curated plant-metadata.txt and uses nothing from it.
###
### Input (data/ER18/raw/):
###   NEON_LeafTraits_master_11.28.2023.csv  per site (438): Vegetation.Type, PlantCode, Family, Genus, Species,
###                                          FractionalCover of the plant whose leaves were sampled
###   species_list.csv, fractional_cover.csv field species list (107 cover codes: family, genus, species, alternate field
###                                          codes, identification notes by C.F. Rick Williams) and per-site cover records
###                                          (474 sites). Copied unchanged from the ESS-DIVE package "Locations, metadata,
###                                          and species cover from field sampling survey associated with NEON AOP survey,
###                                          East River, CO 2018" (Chadwick KD et al. 2020, Watershed Function SFA), local copy
###                                          biogeo_remote/ESSDIVE-submission/other-relevant-packages/Dana-locations_*/data/
###   plant_name_services/                   cached replies of the two name services below (written on the first run or
###                                          with --refresh; the build is offline otherwise):
###     usda_search_<name>.json, usda_profile_<symbol>.json   USDA NRCS PLANTS Database,
###                                          https://plantsservices.sc.egov.usda.gov/api/PlantSearch and /api/PlantProfile
###     ncbi_esearch_<name>.json, ncbi_efetch_<taxid>.xml     NCBI Taxonomy, E-utilities esearch/efetch
###     retrieved_utc.txt                    when the cache was filled
###
### Steps:
###   1. plants: the distinct (Vegetation.Type, PlantCode, Genus, Species) of the leaf file; plant_id =
###      Vegetation.Type:PlantCode:Genus Species exactly as the earlier tables built it (the join key of
###      ER_2018_NEON_vegetation.csv), with the trailing space of "Artemisia " removed. n_sites counts sites.
###   2. field code: the species-list row whose CoverCode or AltFieldCode equals PlantCode (case-insensitive). Then, at
###      every site, the plant's cover record in fractional_cover.csv: the record with that field code, or else the one
###      record with the same FractionalCover as the leaf file. A code missing from the species list (Gram1, SabPro,
###      VacSpp) takes the field code its sites' cover records agree on. Sites whose cover record has another code are
###      counted in n_sites_cover_conflict. Each conflict is resolved by hand in `site_notes` (the script stops on an
###      unresolved one); the leaf file's plant is kept and the note goes to the notes column.
###   3. names looked up: the field-list name of the field code, then the names recorded in the leaf file for every
###      plant_id with that field code (so plant_ids of one field code resolve to one taxon); epithets in
###      lower case, "sp"/"sp."/"spp" -> genus only. One misspelling is corrected before lookup (it is in both raw files):
###      Fragaria virgiana -> Fragaria virginiana. Non-plant cover classes (Bare, Litter, OF) are not looked up.
###   4. USDA PLANTS: the first name that PLANTS accepts (exact match on species, variety/subspecies or genus); if none is
###      accepted, the first that is a PLANTS synonym, followed to its accepted taxon. All usda_* columns come from the
###      accepted taxon's profile.
###   5. NCBI Taxonomy: searched as scientific names, in order: the USDA accepted name, the names of step 3, their
###      binomials, the genus; first match (ncbi_matched_name says which).
###
### Output: data/ER18/ER_2018_NEON_plant-metadata.tsv, tab-separated, one row per plant_id, in sort_order; missing values NA
###         data/ER18/ER_2018_NEON_plant-metadata_columns.tsv: column, description, source (the data dictionary; the same
###           text as the `doc` table below)
###         data/ER18/ER_2018_NEON_plant-metadata.source.json: inputs and MD5s, retrieval date, counts
### Grouping and ordering columns (see "grouping and ordering" below; rules agreed 2026-12-20):
###   vegetation_class   Meadow, Shrubs or Trees by what the plant is (growth_form), not where it was sampled
###   plot_group         taxa with >= 5 sites (all their plant_ids together) keep their own group, named by common_name_alt;
###                      rarer taxa of one genus that together reach 5 sites form "<genus name> (other species)";
###                      the rest are pooled by growth form into other forb / other graminoid / other shrub / other tree;
###                      bare soil and litter into "bare soil or litter"
###   plot_group_rank    groups ranked within vegetation class (Meadow, Shrubs, Trees) by number of sites, pooled last
###   sort_order         vegetation class, growth form, NCBI lineage (taxonomic), taxon, plant_id; cover classes last
### Usage: Rscript scripts/make_er18_plant_metadata.R [--refresh]
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(xml2) })

script = sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
repo = if (length(script)) dirname(dirname(normalizePath(script))) else "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
refresh = "--refresh" %in% commandArgs(TRUE)
raw_dir = file.path(repo, "data/ER18/raw"); cache = file.path(raw_dir, "plant_name_services")
dir.create(cache, showWarnings = FALSE)
out = "data/ER18/ER_2018_NEON_plant-metadata.tsv"
corrections = c("Fragaria virgiana" = "Fragaria virginiana")
# conflicts between the leaf file and the field cover record, resolved by hand: the leaf file's plant is kept
site_notes = c("352-ER18" = paste(
  "352-ER18: leaf file records Engelmann spruce, field cover record says SubFir (subalpine fir) 100%; kept as Engelmann",
  "spruce: the leaf traits are spruce-like (LMA 432 g/m2, leaf N 0.72%, C:N 81; spruce sites median 382, 0.83%, 65;",
  "subalpine fir sites 310, 1.09%, 51) and the neighbouring sites 351-ER18 and 353-ER18 are 100% Engelmann spruce"))
# common_name_alt: a hand-picked common name, often better known to ecologists and in Rocky Mountain field guides than the
# USDA PLANTS standard name (e.g. osha, monument plant, corn lily, king's crown, orange sneezeweed). Not from a database:
# chosen for this table and not checked against a reference. Keyed by the USDA accepted name; every taxon needs one.
common_name_alt = c(
  "Abies lasiocarpa"                          = "subalpine fir",
  "Agastache urticifolia"                     = "nettleleaf horsemint",
  "Anemone multifida"                         = "cutleaf anemone",
  "Aquilegia coerulea var. coerulea"          = "Colorado blue columbine",
  "Arnica mollis"                             = "hairy arnica",
  "Artemisia dracunculus"                     = "tarragon",
  "Artemisia tridentata"                      = "big sagebrush",
  "Bromus inermis"                            = "smooth brome",
  "Caltha leptosepala"                        = "white marsh marigold",
  "Carex"                                     = "sedge",
  "Carex hoodii"                              = "Hood's sedge",
  "Chamerion angustifolium ssp. circumvagum"  = "fireweed",
  "Corydalis caseana"                         = "fitweed",
  "Dasiphora fruticosa"                       = "shrubby cinquefoil",
  "Delphinium barbeyi"                        = "subalpine larkspur",
  "Deschampsia cespitosa"                     = "tufted hairgrass",
  "Elymus"                                    = "wildrye",
  "Erigeron speciosus"                        = "aspen fleabane",
  "Festuca thurberi"                          = "Thurber's fescue",
  "Fragaria virginiana"                       = "Virginia strawberry",
  "Frasera speciosa"                          = "monument plant",
  "Geranium richardsonii"                     = "Richardson's geranium",
  "Geum rossii"                               = "alpine avens",
  "Helianthella quinquenervis"                = "aspen sunflower",
  "Heliomeris multiflora"                     = "showy goldeneye",
  "Heracleum maximum"                         = "cow parsnip",
  "Heterotheca villosa"                       = "hairy golden aster",
  "Hymenoxys hoopesii"                        = "orange sneezeweed",
  "Iris missouriensis"                        = "Rocky Mountain iris",
  "Juncus arcticus"                           = "arctic rush",
  "Juniperus communis"                        = "common juniper",
  "Lathyrus lanszwertii"                      = "aspen peavine",
  "Ligusticum porteri"                        = "osha",
  "Lonicera involucrata var. involucrata"     = "twinberry honeysuckle",
  "Lupinus argenteus"                         = "silvery lupine",
  "Lupinus bakeri"                            = "Baker's lupine",
  "Mertensia ciliata"                         = "mountain bluebells",
  "Mertensia lanceolata"                      = "prairie bluebells",
  "Osmorhiza occidentalis"                    = "western sweet cicely",
  "Picea engelmannii"                         = "Engelmann spruce",
  "Pinus contorta"                            = "lodgepole pine",
  "Populus tremuloides"                       = "quaking aspen",
  "Potentilla pulcherrima"                    = "beautiful cinquefoil",
  "Pyrrocoma crocea"                          = "curlyhead goldenweed",
  "Rhodiola integrifolia"                     = "king's crown",
  "Ribes montigenum"                          = "mountain gooseberry",
  "Rubus idaeus"                              = "wild raspberry",
  "Rumex densiflorus"                         = "dense-flowered dock",
  "Salix"                                     = "willow",
  "Salix boothii"                             = "Booth's willow",
  "Salix brachycarpa"                         = "barren-ground willow",
  "Salix drummondiana"                        = "Drummond's willow",
  "Salix glauca"                              = "grayleaf willow",
  "Salix planifolia"                          = "planeleaf willow",
  "Salix wolfii"                              = "Wolf's willow",
  "Sambucus racemosa var. racemosa"           = "red elderberry",
  "Senecio crassulus"                         = "thickleaf groundsel",
  "Senecio triangularis"                      = "arrowleaf groundsel",
  "Sibbaldia procumbens"                      = "creeping sibbaldia",
  "Sorbus scopulina"                          = "Greene's mountain ash",
  "Symphoricarpos rotundifolius"              = "mountain snowberry",
  "Symphyotrichum"                            = "aster",
  "Thalictrum fendleri"                       = "Fendler's meadow-rue",
  "Vaccinium cespitosum"                      = "dwarf blueberry",
  "Valeriana occidentalis"                    = "western valerian",
  "Veratrum tenuipetalum"                     = "corn lily",
  "Wyethia"                                   = "mule's ears",
  "Wyethia amplexicaulis"                     = "mule's ears")
cover_classes = c(Bare = "bare soil", Litter = "litter (non-photosynthetic vegetation)", OF = "other forb")

## ---------- cached web lookups ----------
fname = function(x) gsub("[^A-Za-z0-9.]+", "_", x)
get_cached = function(file, url, xml = FALSE) {
  f = file.path(cache, file)
  if (refresh || !file.exists(f)) {
    Sys.sleep(0.4)                                    # NCBI: at most 3 requests a second without a key
    ok = tryCatch({ curl::curl_download(url, f, quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (!ok) stop("download failed: ", url)
  }
  if (xml) read_xml(f) else fromJSON(f, simplifyVector = FALSE)
}
# PLANTS name text without authors: italic parts and infraspecific rank words, e.g. "Aquilegia coerulea var. coerulea"
usda_name = function(txt) {
  txt = sub("\\[.*$", "", txt)
  parts = regmatches(txt, gregexpr("<i>[^<]*</i>|\\b(var|ssp|subsp)\\.", txt))[[1]]
  trimws(gsub("\\s+", " ", paste(gsub("</?i>", "", parts), collapse = " ")))
}
# PLANTS symbols whose name is exactly `name` (searched on the binomial, so varieties are found too)
usda_lookup = function(name) {
  q = paste(head(strsplit(name, " ")[[1]], 2), collapse = " ")
  hits = get_cached(paste0("usda_search_", fname(q), ".json"),
                    paste0("https://plantsservices.sc.egov.usda.gov/api/PlantSearch?searchField=Scientific%20Name&searchText=",
                           URLencode(q, reserved = TRUE)))
  genus_only = !grepl(" ", name)
  syms = character(0)
  for (h in hits) {
    p = h$Plant
    if (genus_only && identical(p$Rank, "Genus") && usda_name(p$ScientificName) == name) syms = c(syms, p$Symbol)
    if (!genus_only && tolower(usda_name(h$Text)) == tolower(name)) syms = c(syms, p$Symbol)
  }
  syms
}
# choose the taxon: the first name with an exact match that PLANTS accepts; else the first name matching a synonym
usda_choose = function(names) {
  first_syn = NULL
  for (n in names) for (sym in usda_lookup(n)) {
    pr = usda_profile(sym)
    if (is.na(pr$synonym_symbol)) return(c(pr, list(matched = n)))
    if (is.null(first_syn)) first_syn = c(pr, list(matched = n))
  }
  first_syn
}
usda_profile = function(symbol) {
  p = get_cached(paste0("usda_profile_", symbol, ".json"),
                 paste0("https://plantsservices.sc.egov.usda.gov/api/PlantProfile?symbol=", symbol))
  anc = function(rank) { a = Filter(function(x) identical(x$Rank, rank), p$Ancestors)
                         if (length(a)) usda_name(a[[1]]$ScientificName) else NA_character_ }
  l48 = Filter(function(x) identical(x$Region, "L48"), p$NativeStatuses)
  list(usda_symbol = p$Symbol, usda_synonym_symbol = NA_character_, usda_accepted_name = usda_name(p$ScientificName),
       usda_rank = p$Rank, usda_common_name = if (is.null(p$CommonName)) NA_character_ else p$CommonName,
       usda_family = anc("Family"), usda_order = anc("Order"), usda_group = if (is.null(p$Group)) NA_character_ else p$Group,
       usda_growth_habit = if (length(p$GrowthHabits)) paste(unlist(p$GrowthHabits), collapse = ", ") else NA_character_,
       usda_duration = if (length(p$Durations)) paste(unlist(p$Durations), collapse = ", ") else NA_character_,
       usda_native_status_L48 = if (length(l48)) l48[[1]]$Type else NA_character_,
       synonym_symbol = if (p$Symbol != symbol) symbol else NA_character_)   # for a synonym PLANTS returns the accepted taxon
}
ncbi_lookup = function(name) {
  s = get_cached(paste0("ncbi_esearch_", fname(name), ".json"),
                 paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=taxonomy&retmode=json&term=",
                        URLencode(paste0("\"", name, "\"[Scientific Name]"), reserved = TRUE)))
  ids = unlist(s$esearchresult$idlist)
  if (length(ids) != 1) return(NULL)
  x = get_cached(paste0("ncbi_efetch_", ids, ".xml"),
                 paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=taxonomy&id=", ids), xml = TRUE)
  t = xml_find_first(x, "/TaxaSet/Taxon")
  lin = xml_find_all(t, "LineageEx/Taxon")
  rk = xml_text(xml_find_all(lin, "Rank")); nm = xml_text(xml_find_all(lin, "ScientificName"))
  at = function(r) if (any(rk == r)) nm[rk == r][1] else NA_character_
  start = match("Spermatophyta", nm)                  # lineage from seed plants down
  list(ncbi_taxid = xml_text(xml_find_first(t, "TaxId")), ncbi_name = xml_text(xml_find_first(t, "ScientificName")),
       ncbi_rank = xml_text(xml_find_first(t, "Rank")), ncbi_class = at("class"), ncbi_order = at("order"),
       ncbi_family = at("family"),
       ncbi_lineage = paste(if (is.na(start)) nm else nm[start:length(nm)], collapse = "; "))
}

## ---------- 1. plants ----------
rd = function(f) { x = fread(file.path(raw_dir, f), header = TRUE, colClasses = "character", na.strings = c("NA", ""), encoding = "UTF-8",
                             check.names = FALSE, data.table = FALSE)
                   names(x) = sub("^\ufeff", "", names(x)); x }      # the field files start with a byte-order mark
leaf = rd("NEON_LeafTraits_master_11.28.2023.csv")
leaf$Genus = trimws(leaf$Genus)
leaf$plant_id = paste0(leaf$Vegetation.Type, ":", leaf$PlantCode, ":", leaf$Genus, " ", leaf$Species)
splist = rd("species_list.csv"); splist = splist[!is.na(splist$CoverCode), c("CoverCode", "Family", "Genus", "Species", "AltFieldCode", "Notes")]
cover = rd("fractional_cover.csv"); cover$CoverCode = trimws(cover$CoverCode)

pl = aggregate(SampleSiteCode ~ plant_id + Vegetation.Type + PlantCode + Genus + Species, transform(leaf,
               Genus = ifelse(is.na(Genus), "NA", Genus), Species = ifelse(is.na(Species), "NA", Species)), length)
names(pl)[names(pl) == "SampleSiteCode"] = "n_sites"
pl$Family = leaf$Family[match(pl$plant_id, leaf$plant_id)]
pl[pl == "NA"] = NA

## ---------- 2. field code ----------
alt = strsplit(ifelse(is.na(splist$AltFieldCode), "", splist$AltFieldCode), ",\\s*")
list_code = function(code) { i = which(tolower(splist$CoverCode) == tolower(code) |
                                       vapply(alt, function(a) tolower(code) %in% tolower(a), logical(1)))
                             if (length(i)) splist$CoverCode[i[1]] else NA_character_ }
site_codes = function(pid, code) {                    # the cover record of the plant at each of its sites
  s = leaf[leaf$plant_id == pid, ]
  vapply(seq_len(nrow(s)), function(k) {
    cr = cover[cover$SampleSiteCode == s$SampleSiteCode[k], ]
    if (!is.na(code) && code %in% cr$CoverCode) return(code)
    same = cr$CoverCode[cr$FractionalCover %in% s$FractionalCover[k]]
    if (length(same) == 1) same else NA_character_ }, character(1))
}
pl$field_code = vapply(pl$PlantCode, list_code, character(1))
pl$field_code_source = ifelse(is.na(pl$field_code), NA, "species_list")
pl$n_sites_cover_confirmed = pl$n_sites_cover_conflict = NA_integer_
pl$cover_conflict_sites = NA_character_
for (i in seq_len(nrow(pl))) {
  sc = site_codes(pl$plant_id[i], pl$field_code[i])
  if (is.na(pl$field_code[i])) {
    u = unique(na.omit(sc)); if (length(u) == 1) { pl$field_code[i] = u; pl$field_code_source[i] = "fractional_cover" }
  }
  conflict = !is.na(sc) & sc != pl$field_code[i]
  pl$n_sites_cover_confirmed[i] = sum(sc %in% pl$field_code[i])
  pl$n_sites_cover_conflict[i] = sum(conflict)
  if (any(conflict)) pl$cover_conflict_sites[i] = paste0(leaf$SampleSiteCode[leaf$plant_id == pl$plant_id[i]][conflict],
                                                         " (", sc[conflict], ")", collapse = "; ")
}
m = match(pl$field_code, splist$CoverCode)
pl$field_family = splist$Family[m]; pl$field_genus = splist$Genus[m]; pl$field_species = splist$Species[m]
pl$field_notes = trimws(splist$Notes[m])
pl[pl == "NA"] = NA

## ---------- 3-5. names ----------
clean = function(g, s) {
  if (is.na(g)) return(NA_character_)
  s = tolower(trimws(s)); n = if (is.na(s) || s %in% c("sp", "sp.", "spp", "spp.")) g else paste(g, s)
  n = sub(" ssp\\. ", " ssp. ", n)
  if (n %in% names(corrections)) corrections[[n]] else n
}
conf = unlist(lapply(na.omit(pl$cover_conflict_sites), function(x) sub(" .*", "", strsplit(x, "; ")[[1]])))
if (length(setdiff(conf, names(site_notes)))) stop("unresolved cover conflicts: ", paste(setdiff(conf, names(site_notes)), collapse = ", "))
pl$notes = vapply(pl$plant_id, function(p) { k = intersect(leaf$SampleSiteCode[leaf$plant_id == p], names(site_notes))
                                             if (length(k)) paste(site_notes[k], collapse = "; ") else NA_character_ }, character(1))
pl$cover_class = ifelse(pl$field_code %in% names(cover_classes), cover_classes[pl$field_code], NA)
res = vector("list", nrow(pl))
for (i in seq_len(nrow(pl))) {
  same = which(pl$field_code %in% pl$field_code[i])      # plant_ids with the same field code share their names
  cand = unique(na.omit(c(clean(pl$field_genus[i], pl$field_species[i]),
                          vapply(same, function(j) clean(pl$Genus[j], pl$Species[j]), character(1)))))
  if (!is.na(pl$cover_class[i])) cand = character(0)
  u = if (length(cand)) usda_choose(cand) else NULL
  used = if (is.null(u)) NA_character_ else u$matched
  binom = function(x) paste(head(strsplit(x, " ")[[1]], 2), collapse = " ")
  nc_names = unique(c(if (!is.null(u)) u$usda_accepted_name, cand,
                      if (!is.null(u)) binom(u$usda_accepted_name), vapply(cand, binom, ""),
                      if (length(cand)) sub(" .*", "", cand[1])))           # then the binomial, then the genus
  nc = NULL; nc_used = NA_character_
  for (n in nc_names) { nc = ncbi_lookup(n); if (!is.null(nc)) { nc_used = n; break } }
  res[[i]] = c(list(names_tried = if (length(cand)) paste(cand, collapse = " | ") else NA_character_,
                    usda_matched_name = used, ncbi_matched_name = nc_used),
               if (is.null(u)) list() else u[setdiff(names(u), c("synonym_symbol", "matched", "usda_synonym_symbol"))],
               if (!is.null(u) && !is.na(u$synonym_symbol)) list(usda_synonym_symbol = u$synonym_symbol) else list(),
               if (is.null(nc)) list() else nc)
}
cols = c("names_tried", "usda_matched_name", "ncbi_matched_name", "usda_symbol", "usda_synonym_symbol", "usda_accepted_name", "usda_rank",
         "usda_common_name", "usda_family", "usda_order", "usda_group", "usda_growth_habit", "usda_duration",
         "usda_native_status_L48", "ncbi_taxid", "ncbi_name", "ncbi_rank", "ncbi_class", "ncbi_order", "ncbi_family",
         "ncbi_lineage")
R = as.data.frame(do.call(rbind, lapply(res, function(r) vapply(cols, function(k)
      if (is.null(r[[k]])) NA_character_ else as.character(r[[k]]), character(1)))), check.names = FALSE)
pl = cbind(pl, R)

## ---------- derived ----------
vt = c(Meadow = "M", Shrubs = "S", Trees = "T")
habit = function(h) {                                  # one growth form from the USDA habits (listed alphabetically there)
  if (is.na(h)) return(NA_character_)
  for (k in c("Graminoid", "Forb/herb", "Shrub", "Subshrub", "Tree")) if (grepl(k, h, fixed = TRUE)) return(k)
  h
}
miss = setdiff(na.omit(pl$usda_accepted_name), names(common_name_alt))
if (length(miss)) stop("no common_name_alt for: ", paste(miss, collapse = ", "))
pl$common_name_alt = ifelse(is.na(pl$usda_accepted_name), pl$cover_class, common_name_alt[pl$usda_accepted_name])
pl$growth_form = vapply(pl$usda_growth_habit, habit, character(1))
pl$taxon = ifelse(is.na(pl$usda_accepted_name), pl$cover_class, pl$usda_accepted_name)
by_taxon = split(pl[, c("Vegetation.Type", "n_sites")], pl$taxon)
pl$vegetation_types_sampled = vapply(pl$taxon, function(t) paste(vt[sort(unique(by_taxon[[t]]$Vegetation.Type))], collapse = ""), character(1))
pl$n_sites_taxon = vapply(pl$taxon, function(t) sum(by_taxon[[t]]$n_sites), integer(1))
pl$name_differs_from_recorded = !is.na(pl$usda_accepted_name) &
  tolower(pl$usda_accepted_name) != tolower(vapply(seq_len(nrow(pl)), function(i) clean(pl$Genus[i], pl$Species[i]), character(1)))
pl$display_name = ifelse(is.na(pl$taxon), NA, paste0(pl$taxon, " (", vt[pl$Vegetation.Type], ")"))
pl$display_common_name = ifelse(is.na(pl$common_name_alt), pl$display_name, paste0(pl$common_name_alt, " (", vt[pl$Vegetation.Type], ")"))

## ---------- grouping and ordering ----------
min_sites = 5
classes = c("Meadow", "Shrubs", "Trees")
form_class = c("Forb/herb" = "Meadow", "Graminoid" = "Meadow", "Shrub" = "Shrubs", "Subshrub" = "Shrubs", "Tree" = "Trees")
pl$vegetation_class = ifelse(is.na(pl$growth_form), pl$Vegetation.Type, form_class[pl$growth_form])
genus = sub(" .*", "", pl$taxon)
other = c("Forb/herb" = "other forb", "Graminoid" = "other graminoid", "Shrub" = "other shrub", "Subshrub" = "other shrub",
          "Tree" = "other tree")
rare = pl$n_sites_taxon < min_sites
genus_rare_sites = tapply(pl$n_sites[rare], genus[rare], sum)        # sites of a genus's rare taxa together
pl$plot_group = ifelse(!rare, pl$common_name_alt,
                 ifelse(!is.na(pl$usda_accepted_name) & genus %in% names(genus_rare_sites)[genus_rare_sites >= min_sites],
                        paste0(ifelse(genus %in% names(common_name_alt), common_name_alt[genus], genus), " (other species)"),
                 ifelse(!is.na(pl$growth_form), other[pl$growth_form],
                 ifelse(pl$field_code %in% "OF", "other forb", "bare soil or litter"))))
gs = aggregate(n_sites ~ plot_group + vegetation_class, pl, sum)
stopifnot(!anyDuplicated(gs$plot_group))                               # a group sits in one vegetation class
pooled = grepl("^other |\\(other species\\)$|^bare soil", gs$plot_group)
gs = gs[order(match(gs$vegetation_class, classes), pooled, -gs$n_sites, gs$plot_group), ]
pl$plot_group_rank = match(pl$plot_group, gs$plot_group)
pl$plot_group_sites = gs$n_sites[match(pl$plot_group, gs$plot_group)]
forms = c("Tree", "Shrub", "Subshrub", "Forb/herb", "Graminoid")
pl = pl[order(match(pl$vegetation_class, classes), is.na(pl$growth_form), match(pl$growth_form, forms),
              pl$ncbi_lineage, pl$taxon, pl$plant_id), ]
pl$sort_order = seq_len(nrow(pl))

## ---------- output ----------
doc = data.frame(column = character(0), description = character(0), source = character(0))
d = function(col, desc, src) doc[nrow(doc) + 1, ] <<- c(col, desc, src)
d("plant_id", "join key: Vegetation.Type:PlantCode:Genus Species as recorded (Artemisia trailing space removed)", "leaf traits file")
d("vegetation_type", "Meadow, Shrubs or Trees: the vegetation type of the sites", "leaf traits file (Vegetation.Type)")
d("plant_code", "field code recorded with the leaf sample", "leaf traits file (PlantCode)")
d("recorded_family", "family as recorded", "leaf traits file (Family)")
d("recorded_genus", "genus as recorded", "leaf traits file (Genus)")
d("recorded_species", "species as recorded", "leaf traits file (Species)")
d("n_sites", "number of the 438 sites whose leaf sample is this plant_id", "counted in the leaf traits file")
d("field_code", "cover code of the plant in the field species list", "species_list.csv (CoverCode/AltFieldCode); for codes not in it, the sites' records in fractional_cover.csv")
d("field_code_source", "species_list or fractional_cover: how field_code was found", "this script")
d("n_sites_cover_confirmed", "sites whose cover record carries field_code", "fractional_cover.csv")
d("n_sites_cover_conflict", "sites whose matching cover record carries another code", "fractional_cover.csv")
d("cover_conflict_sites", "those sites, with the code in the cover record", "fractional_cover.csv")
d("notes", "how a cover conflict was resolved (the leaf file's plant is kept) and why", "this script (site_notes), from the leaf traits and fractional_cover.csv")
d("field_family", "family in the field species list", "species_list.csv (Family)")
d("field_genus", "genus in the field species list", "species_list.csv (Genus)")
d("field_species", "species in the field species list", "species_list.csv (Species)")
d("field_notes", "identification notes (synonyms, revised determinations)", "species_list.csv (Notes; C.F. Rick Williams)")
d("cover_class", "for non-plant cover classes: what the code means", "species_list.csv (Notes)")
d("names_tried", "names looked up in USDA PLANTS and NCBI, in order (field-list name, then the recorded names of all plant_ids with this field code; epithets lower case, sp/spp -> genus; Fragaria virgiana corrected to virginiana)", "this script")
d("usda_matched_name", "the name that matched a PLANTS name: the first of names_tried that PLANTS accepts, else the first that is a PLANTS synonym", "USDA PLANTS PlantSearch")
d("ncbi_matched_name", "the name that matched an NCBI scientific name: the USDA accepted name, names_tried, their binomials, then the genus (so ncbi_rank can be above the plant's rank)", "NCBI Taxonomy esearch")
d("usda_symbol", "PLANTS symbol of the accepted taxon", "USDA PLANTS PlantProfile")
d("usda_synonym_symbol", "PLANTS symbol of the matched name when it is a synonym", "USDA PLANTS PlantProfile")
d("usda_accepted_name", "accepted scientific name, without authors", "USDA PLANTS PlantProfile")
d("usda_rank", "rank of the accepted taxon (Species, Variety, Genus)", "USDA PLANTS PlantProfile")
d("usda_common_name", "PLANTS common name of the accepted taxon", "USDA PLANTS PlantProfile")
d("common_name_alt", "alternative common name, often better recognized than the PLANTS name (e.g. osha, monument plant, corn lily); cover_class for non-plant classes", "hand-picked in this script (common_name_alt), from names in common use in Rocky Mountain field guides and ecology; not from a database, not checked against a reference")
d("usda_family", "family", "USDA PLANTS PlantProfile (Ancestors)")
d("usda_order", "order", "USDA PLANTS PlantProfile (Ancestors)")
d("usda_group", "Dicot, Monocot or Gymnosperm", "USDA PLANTS PlantProfile")
d("usda_growth_habit", "PLANTS growth habits", "USDA PLANTS PlantProfile")
d("usda_duration", "Perennial, Annual, Biennial", "USDA PLANTS PlantProfile")
d("usda_native_status_L48", "native or introduced in the lower 48 states", "USDA PLANTS PlantProfile")
d("ncbi_taxid", "NCBI Taxonomy id", "NCBI Taxonomy (esearch on the USDA accepted name, else names_tried)")
d("ncbi_name", "NCBI scientific name", "NCBI Taxonomy (efetch)")
d("ncbi_rank", "NCBI rank", "NCBI Taxonomy (efetch)")
d("ncbi_class", "class", "NCBI Taxonomy (efetch, LineageEx)")
d("ncbi_order", "order", "NCBI Taxonomy (efetch, LineageEx)")
d("ncbi_family", "family", "NCBI Taxonomy (efetch, LineageEx)")
d("ncbi_lineage", "lineage from Spermatophyta to the taxon", "NCBI Taxonomy (efetch, LineageEx)")
d("growth_form", "one growth form: the first of Graminoid, Forb/herb, Shrub, Subshrub, Tree found in usda_growth_habit (PLANTS lists several in alphabetical order, e.g. Shrub, Tree for sagebrush)", "derived from usda_growth_habit")
d("taxon", "usda_accepted_name, or cover_class for non-plant classes", "derived")
d("name_differs_from_recorded", "TRUE when the accepted name differs from the recorded genus and species", "derived")
d("vegetation_types_sampled", "vegetation types (M, S, T) where this taxon was sampled, over all plant_ids", "derived from the leaf traits file")
d("n_sites_taxon", "sites with this taxon, over all plant_ids", "derived from the leaf traits file")
d("display_name", "taxon (M/S/T of this plant_id's vegetation type)", "derived")
d("display_common_name", "common_name_alt (M/S/T of this plant_id's vegetation type)", "derived")
d("vegetation_class", "Meadow, Shrubs or Trees by what the plant is: Forb/herb and Graminoid -> Meadow, Shrub and Subshrub -> Shrubs, Tree -> Trees; cover classes take their vegetation_type. Differs from vegetation_type when a plant was sampled in another vegetation type (e.g. subalpine fir in a shrub site)", "derived from growth_form")
d("plot_group", "group for figures: a taxon with >= 5 sites over all its plant_ids keeps its own group (named by common_name_alt); rarer taxa of one genus that together have >= 5 sites form '<genus> (other species)'; the rest are pooled as other forb / other graminoid / other shrub / other tree, and bare soil and litter as 'bare soil or litter'", "derived from n_sites_taxon, growth_form, common_name_alt")
d("plot_group_rank", "rank of plot_group: Meadow groups, then Shrubs, then Trees; within each, by number of sites (most first), pooled groups last", "derived")
d("plot_group_sites", "number of sites in plot_group", "derived from n_sites")
d("sort_order", "row order 1..n for listing plants: vegetation_class (Meadow, Shrubs, Trees), growth_form (Tree, Shrub, Subshrub, Forb/herb, Graminoid), ncbi_lineage (keeps families and orders together), taxon, plant_id; cover classes last in their class", "derived")

ren = c(Vegetation.Type = "vegetation_type", PlantCode = "plant_code", Family = "recorded_family",
        Genus = "recorded_genus", Species = "recorded_species")
names(pl)[match(names(ren), names(pl))] = ren
pl = pl[order(pl$sort_order), doc$column]
stopifnot(!anyDuplicated(pl$plant_id), sum(pl$n_sites) == nrow(leaf),
          !any(vapply(pl, function(v) any(grepl("\t", v)), logical(1))))
fwrite(pl, file.path(repo, out), sep = "\t", na = "NA", quote = FALSE, eol = "\n")
fwrite(doc, file.path(repo, sub("\\.tsv$", "_columns.tsv", out)), sep = "\t", quote = FALSE, eol = "\n")

ret = file.path(cache, "retrieved_utc.txt")
if (refresh || !file.exists(ret)) writeLines(format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), ret)
md5 = function(f) unname(tools::md5sum(f))
inp = c("NEON_LeafTraits_master_11.28.2023.csv", "species_list.csv", "fractional_cover.csv")
meta = list(inputs = lapply(setNames(inp, inp), function(f) md5(file.path(raw_dir, f))),
            field_package = list(title = "Locations, metadata, and species cover from field sampling survey associated with NEON AOP survey, East River, CO 2018",
                                 authors = "Chadwick KD et al.", year = 2020, project = "Watershed Function SFA"),
            name_services = list(usda = "https://plantsservices.sc.egov.usda.gov/api", ncbi = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils",
                                 cache = "data/ER18/raw/plant_name_services", retrieved_utc = readLines(ret)),
            corrections = as.list(corrections), site_notes = as.list(site_notes), built_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
            n_plants = nrow(pl), n_usda_matched = sum(!is.na(pl$usda_symbol)), n_ncbi_matched = sum(!is.na(pl$ncbi_taxid)),
            n_cover_conflict_sites = sum(pl$n_sites_cover_conflict))
write_json(meta, file.path(repo, sub("\\.tsv$", ".source.json", out)), auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("%d plants; USDA matched %d, NCBI matched %d; %d sites with a conflicting cover record\nWrote %s\n",
            nrow(pl), meta$n_usda_matched, meta$n_ncbi_matched, meta$n_cover_conflict_sites, out))
