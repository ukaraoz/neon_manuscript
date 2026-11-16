#########
### Sample metadata for every coverage (FASTQ) column in bins2traits_final_wcoverage.txt.
### FASTQ seq-unit ids (run.lane.flowcell.barcode) are matched to
### ersynthesis_metadata.xlsx (sheet "ersynthesis_metadata"), column
### `QC_and_Genome_Assembly.Filtered Data` (comma-separated when a sample has several FASTQs).
### Output: data/fastq2metadata.tsv, one row per coverage column (986), with
###   column           : coverage column name in bins2traits_final_wcoverage.txt
###   fastq_id         : seq-unit id
###   use              : FALSE for the 9 duplicate columns without ".filter-METAGENOME" (keep 977)
###   match_status     : matched / not in metadata / matched (multiple rows: ...)
###   + all metadata columns of the matching single-sample row
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
})
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
metadata_file = "/Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx"
fastq_re = "^[0-9]+\\.[0-9]+\\.[0-9]+\\.[A-Za-z0-9-]+"

# coverage columns
header = strsplit(readLines(file.path(base, "data/bins2traits_final_wcoverage.txt"), n = 1), "\t")[[1]]
cov = tibble::tibble(column = grep(" Relative Abundance \\(%\\)$", header, value = TRUE)) %>%
  dplyr::mutate(fastq_id = stringr::str_extract(column, fastq_re),
                filter_metagenome = stringr::str_detect(column, stringr::fixed(".filter-METAGENOME_mapped.sort"))) %>%
  dplyr::group_by(fastq_id) %>%
  dplyr::mutate(use = dplyr::n() == 1 | filter_metagenome) %>%
  dplyr::ungroup()
stopifnot(!anyNA(cov$fastq_id), sum(cov$use) == dplyr::n_distinct(cov$fastq_id))

# metadata: one row per FASTQ
meta = readxl::read_excel(metadata_file, sheet = "ersynthesis_metadata")
meta_long = meta %>%
  dplyr::mutate(metadata_row = dplyr::row_number() + 1) %>%   # spreadsheet row (header = row 1)
  dplyr::filter(!is.na(`QC_and_Genome_Assembly.Filtered Data`)) %>%
  tidyr::separate_rows(`QC_and_Genome_Assembly.Filtered Data`, `QC_and_Genome_Assembly.Filtered Data.bp`, sep = ",") %>%
  dplyr::mutate(across(c(`QC_and_Genome_Assembly.Filtered Data`, `QC_and_Genome_Assembly.Filtered Data.bp`), stringr::str_trim),
                fastq_id = stringr::str_extract(`QC_and_Genome_Assembly.Filtered Data`, fastq_re),
                fastq_bp = suppressWarnings(as.numeric(`QC_and_Genome_Assembly.Filtered Data.bp`))) %>%
  dplyr::filter(!is.na(fastq_id))

# a FASTQ can appear in its own sample row and in co-assembly rows: prefer the single-sample row
hits = meta_long %>% dplyr::filter(fastq_id %in% cov$fastq_id)
multi = hits %>% dplyr::count(fastq_id) %>% dplyr::filter(n > 1)
best = hits %>%
  dplyr::group_by(fastq_id) %>%
  dplyr::mutate(n_metadata_rows = dplyr::n(),
                other_rows = paste(setdiff(paste0(project, ":", sample, " (row ", metadata_row, ", coassembly=", coassembly, ")"),
                                           character(0)), collapse = "; ")) %>%
  dplyr::arrange(coassembly, metadata_row, .by_group = TRUE) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

out = cov %>%
  dplyr::left_join(best, by = "fastq_id") %>%
  dplyr::mutate(match_status = dplyr::case_when(is.na(sample) ~ "not in metadata",
                                                n_metadata_rows > 1 ~ paste0("matched (", n_metadata_rows, " rows; single-sample row used)"),
                                                TRUE ~ "matched")) %>%
  dplyr::select(column, fastq_id, use, match_status, metadata_row, fastq_bp, other_rows, everything(), -filter_metagenome) %>%
  dplyr::select(-n_metadata_rows)
write.table(out, file.path(base, "data/fastq2metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

message(nrow(out), " coverage columns (", sum(out$use), " used); ", dplyr::n_distinct(out$fastq_id), " FASTQ ids")
print(table(out$match_status[out$use]))
message("FASTQs used that are not in the metadata:"); print(out$fastq_id[out$use & out$match_status == "not in metadata"])
message("samples covered (used columns): ", dplyr::n_distinct(out$sample[out$use], na.rm = TRUE))
print(out %>% dplyr::filter(use) %>% dplyr::count(project, modality, coassembly) %>% as.data.frame())
