# Build the sequencing-library metadata table for the floodplain_sediment analysis
# (Keiluweit / Fendorf East River floodplain time series, GOLD Gs0151851 + Gs0141020).
#
# One row per library: 72 metagenomes (MG) + 36 metatranscriptomes (MTX).
# Sources:
#   - ersynthesis_metadata.xlsx (sheet ersynthesis_metadata), rows with project keiluweit-*
#   - img_metadata.txt (Perlmutter: ~/m3855/data/img_metadata.txt): IMG sample names
#     <surf|deep>_<1|3>_<flooded|dry>_<year>_<N> and JGI project IDs of the 72 MG
#   - listings of the Perlmutter fastq folder and IMG_Data/taxon_id folder (to check that files exist)
#
# Usage:
#   Rscript make_floodplain_sediment_metadata.R <ersynthesis_metadata.xlsx> <img_metadata.txt> \
#     <fastq_listing.txt> <imgdir_listing.txt> <out_prefix>

suppressMessages({
  library(readxl)
  library(dplyr)
  library(writexl)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
xlsx_file <- args[1]; img_file <- args[2]; fq_list <- args[3]; img_list <- args[4]; out_prefix <- args[5]

fastq_dir <- "/global/cfs/cdirs/m4915/ersynthesis/data/Filtered_Raw_Data"
img_dir   <- "/global/cfs/cdirs/m4915/ersynthesis/data/IMG_Data/taxon_id"

d <- read_excel(xlsx_file, sheet = "ersynthesis_metadata", guess_max = 5000)
k <- d %>% filter(grepl("^keiluweit-floodplain_timeseries", project))
stopifnot(nrow(k) == 108)

im <- read.delim(img_file, colClasses = "character")
fq <- readLines(fq_list)
imgdirs <- readLines(img_list)

k <- k %>%
  mutate(taxon_oid = as.character(`taxon-oid`),
         num = sub("^eastriver_m[gt]_", "", sample))

# IMG sample names for the MG
mg <- k %>% filter(modality == "MG") %>%
  left_join(im %>% select(img_id, img_sample_name = sample, jgi_project_id, fastq_id),
            by = c("taxon_oid" = "img_id"))
stopifnot(!any(is.na(mg$img_sample_name)),
          all(mg$Ga == im$analysis_project_id[match(mg$taxon_oid, im$img_id)]),
          all(sub("\\.filter-.*", "", mg$`QC_and_Genome_Assembly.Filtered Data`) == mg$fastq_id))

# MTX: eastriver_mt_N pairs with eastriver_mg_N (JGI project names, project ID order, NCBI dates)
mt <- k %>% filter(modality == "MTX") %>%
  mutate(paired_library = paste0("eastriver_mg_", num))
stopifnot(all(mt$paired_library %in% mg$sample))
mg <- mg %>%
  mutate(paired_library = ifelse(grepl("^eastriver_mg_", sample) &
                                   paste0("eastriver_mt_", num) %in% mt$sample,
                                 paste0("eastriver_mt_", num), NA_character_))
mt <- mt %>%
  left_join(mg %>% select(sample, img_sample_name), by = c("paired_library" = "sample")) %>%
  mutate(jgi_project_id = NA_character_)

out <- bind_rows(mg, mt) %>%
  mutate(
    replicate_group = sub("_[0-9]+$", "", img_sample_name),
    img_sample_name = ifelse(modality == "MG", img_sample_name, NA_character_),
    location    = sub("^[a-z]+_([0-9])_.*", "\\1", replicate_group),
    depth_layer = c(surf = "surface", deep = "deep")[sub("_.*", "", replicate_group)],
    year        = substr(as.character(sampling_date), 1, 4),
    fastq       = `QC_and_Genome_Assembly.Filtered Data`,
    fastq_exists = fastq %in% fq,
    img_data_folder = ifelse(modality == "MG" & taxon_oid %in% imgdirs,
                             file.path(img_dir, taxon_oid), NA_character_)
  )

# consistency checks between the IMG names and the workbook
stopifnot(all(out$fastq_exists),
          all(out$year == sub(".*_(20[0-9]{2})$", "\\1", out$replicate_group)),
          all(ifelse(grepl("_flooded_", out$replicate_group), "flooded", "drained") == out$`flooded/drained`),
          all(sum(!is.na(out$img_data_folder)) == 72))
# latitude is one value per location
stopifnot(all(table(out$latitude, out$location) %in% c(0, sum(out$location == "1"), sum(out$location == "3"))))

out <- out %>%
  group_by(replicate_group, modality) %>%
  mutate(n_in_group = n()) %>% ungroup() %>%
  transmute(
    library = sample,
    modality,
    project,
    Gs, Gb, Ga,
    `taxon-oid` = taxon_oid,
    jgi_project_id,
    img_sample_name,
    paired_library,
    replicate_group,
    year,
    sampling_date = as.character(sampling_date),
    `flooded/drained`,
    location,
    depth_layer,
    `depth (cm)`,
    latitude = as.numeric(latitude),
    longitude = as.numeric(longitude),
    `altitude (m)`,
    `Site Name`,
    `Filtered Data` = fastq,
    `Filtered Data.NERSC_parent_folder` = fastq_dir,
    `Filtered Data.bp` = as.numeric(`QC_and_Genome_Assembly.Filtered Data.bp`),
    `Filtered Data.Gbp` = round(as.numeric(`QC_and_Genome_Assembly.Filtered Data.bp`) / 1e9, 3),
    `assembly-source`,
    img_data_folder,
    source_file = file
  ) %>%
  arrange(desc(modality == "MG"), year, sampling_date, replicate_group, library)

stopifnot(nrow(out) == 108, sum(out$modality == "MG") == 72, sum(out$modality == "MTX") == 36)

desc <- tribble(
  ~column, ~description,
  "library", "Library name used by JGI / ersynthesis (sample column of ersynthesis_metadata).",
  "modality", "MG = metagenome, MTX = metatranscriptome.",
  "project", "ersynthesis project label, keiluweit-floodplain_timeseries-<GOLD study>.",
  "Gs", "GOLD study (from the GOLD public export).",
  "Gb", "GOLD biosample. Each MTX has its own biosample, not the MG one.",
  "Ga", "GOLD analysis project (MTX: the 'Annotation' project).",
  "taxon-oid", "IMG taxon OID of the assembly.",
  "jgi_project_id", "JGI sequencing project ID (MG only, from img_metadata.txt).",
  "img_sample_name", "IMG sample name, <surf|deep>_<location>_<flooded|dry>_<year>_<N> (MG only).",
  "paired_library", "MTX <-> MG pair (eastriver_mt_N <-> eastriver_mg_N). Inferred from JGI project names, project ID order and NCBI dates; no file states it.",
  "replicate_group", "Triplicate group = IMG sample name without the trailing number. MTX take the group of their paired MG.",
  "year", "Sampling year.",
  "sampling_date", "Collection date.",
  "flooded/drained", "Hydrologic condition at sampling.",
  "location", "Sampling location 1 or 3 from the IMG name; reading these as MCB1 / MCB3 is an inference from the OSTI text.",
  "depth_layer", "surface or deep, from the IMG name.",
  "depth (cm)", "Depth interval from ersynthesis_metadata (2017: per-core ranges; 2018-19: 30-40 / 70-80, three 30-70 entries to check).",
  "latitude", "From ersynthesis_metadata; one value per location.",
  "longitude", "From ersynthesis_metadata.",
  "altitude (m)", "From ersynthesis_metadata.",
  "Site Name", "From ersynthesis_metadata.",
  "Filtered Data", "JGI filtered reads (MG: filter-METAGENOME, MTX: filter-MTF).",
  "Filtered Data.NERSC_parent_folder", "Perlmutter folder holding the fastq (all 108 checked to exist).",
  "Filtered Data.bp", "Bases in the filtered fastq.",
  "Filtered Data.Gbp", "bp / 1e9.",
  "assembly-source", "img = IMG assembly downloaded (MG). MTX IMG assemblies exist on the JGI portal but are not downloaded.",
  "img_data_folder", "Perlmutter IMG_Data folder with <oid>.a.fna / .a.faa etc. (MG only).",
  "source_file", "JGI report file the MG row came from in ersynthesis_metadata."
)
stopifnot(all(desc$column == names(out)))

write.table(out, paste0(out_prefix, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write_xlsx(list(libraries = out, columns = desc), paste0(out_prefix, ".xlsx"))
cat("wrote", nrow(out), "libraries to", out_prefix, ".tsv/.xlsx\n")
print(table(out$year, out$modality))
print(table(out$replicate_group, out$modality))
