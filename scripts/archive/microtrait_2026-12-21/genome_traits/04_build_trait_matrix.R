### Step 4: combine microtrait and additional-HMM results into the final genome x trait matrix.
### Replaces the matrix-building part of scripts/prepare_analysis_inputs_traits.R (its QC exports and the unfinished
### sample-weighting block are not carried over).
###   1. combined matrix: microtrait traits (granularity 3) + additional traits/HMM hits (step 3) + microtrait HMM hits
###      + microtrait rules, joined by genome id
###   2. optional curated aerobic ammonia oxidation / methane oxidation (pmo/amo) calls replace microtrait's
###   3. taxonomy (GTDB-Tk), then the trait redefinitions of trait_rules.R (matrix_trait_rules)
###   4. final matrix: id, taxonomy, the columns listed in trait_matrix.final_columns_file
###   5. optional: final matrix joined to a genome x sample abundance table
### Outputs (trait_matrix.out_dir): genome_traits_final.tsv, genome_traits_full.tsv (all columns),
###   genome_traits_final_wabundance.tsv (if an abundance table is given).
### Usage: Rscript 04_build_trait_matrix.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R")); source(file.path(here, "trait_rules.R"))
cfg = config_arg(); t = cfg$trait_matrix
mt_dir = t$microtrait_tables_dir %||% cfg$microtrait$tables_dir

# ---- 1. combined matrix ----
mt_traits = read_tsv_plain(file.path(mt_dir, "trait_matrixatgranularity3.txt"))
mt_hmms   = read_tsv_plain(file.path(mt_dir, "hmm_matrix.txt"))
mt_rules  = read_tsv_plain(file.path(mt_dir, "rule_matrix.txt"))
add       = read_tsv_plain(t$additional_traits_file %||% cfg$additional_hmms$out_file)
m = mt_traits %>%
  dplyr::left_join(add, by = "id") %>%
  dplyr::left_join(mt_hmms, by = "id") %>%
  dplyr::left_join(mt_rules, by = "id")
message(sprintf("combined matrix: %d genomes x %d columns", nrow(m), ncol(m)))

# ---- 2. curated pmo/amo calls ----
AMO = "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation"
PMO = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway"
if (!is.null(t$amopmo_file)) {
  amopmo = read_tsv_plain(t$amopmo_file) %>% dplyr::select(id, all_of(c(AMO, PMO)))
  m = m %>% dplyr::select(-all_of(c(AMO, PMO))) %>% dplyr::left_join(amopmo, by = "id")
  message("pmo/amo calls from ", t$amopmo_file, " (", sum(m$id %in% amopmo$id), " of ", nrow(m), " genomes listed)")
} else message("no amopmo_file: microtrait's ammonia/methane oxidation calls are kept")

# ---- 3. taxonomy and trait redefinitions ----
tax = read_gtdb_taxonomy(unlist(t$taxonomy_files))
tax_cols = colnames(tax)[-1]
message(sprintf("taxonomy for %d of %d genomes", sum(m$id %in% tax$user_genome), nrow(m)))
full = m %>% dplyr::left_join(tax, by = c("id" = "user_genome")) %>%
  apply_rules(matrix_trait_rules) %>%
  dplyr::rename(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:aerobic methane oxidation pathway` = all_of(PMO)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:hydrogenotrophy from H2/CO2`)

# ---- 4. final matrix ----
final_cols = readLines(t$final_columns_file)
miss = setdiff(final_cols, colnames(full))
if (length(miss)) stop("final columns not in the matrix: ", paste(head(miss, 10), collapse = " | "))
final = full %>% dplyr::select(id, all_of(tax_cols), all_of(final_cols))
write_tsv_plain(final, file.path(t$out_dir, "genome_traits_final.tsv"))
write_tsv_plain(full, file.path(t$out_dir, "genome_traits_full.tsv"))

# ---- 5. with abundance ----
if (!is.null(t$abundance_file)) {
  ab = read_tsv_plain(t$abundance_file)
  names(ab)[1] = "genome"
  ab = ab %>% dplyr::filter(!genome %in% (t$abundance_drop_rows %||% character()))
  if (isTRUE(t$abundance_renormalize)) ab = ab %>% dplyr::mutate(across(-genome, ~ . / sum(., na.rm = TRUE) * 100))
  wab = ab %>% dplyr::left_join(final, by = c("genome" = "id")) %>%
    dplyr::select(genome, all_of(tax_cols), all_of(final_cols), everything())
  write_tsv_plain(wab, file.path(t$out_dir, "genome_traits_final_wabundance.tsv"))
}
