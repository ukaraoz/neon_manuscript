### Step 4: combine microtrait and additional-HMM results into the final genome x trait matrix.
### Replaces the matrix-building part of scripts/prepare_analysis_inputs_traits.R (its QC exports and the unfinished
### sample-weighting block are not carried over).
###   1. combined matrix: microtrait traits (granularity 3) + additional traits/HMM hits (step 3) + microtrait HMM hits
###      + microtrait rules, joined by genome id; plus [NiFe]-hydrogenase subgroup flags from step 9
###      (hyd_tree.work_dir/hyd_genome_calls.tsv; set hyd_tree: null to build without them) and the DsrAB type
###      calls from step 11 (dsr_tree.work_dir/dsr_genome_calls.tsv; dsr_tree: null to build without them); group 4
###      [NiFe] H2 evolution from the group 4 tree + HypA-F (hyd4_tree.work_dir; hyd4_tree: null = any group 4 HMM hit)
###   2. optional curated aerobic ammonia oxidation / methane oxidation (pmo/amo) calls replace microtrait's
###   3. taxonomy (GTDB-Tk), then the trait redefinitions of trait_rules.R (matrix_trait_rules)
###   4. final matrix: id, taxonomy, the columns listed in trait_matrix.final_columns_file
###   5. optional: final matrix joined to a genome x sample abundance table
### Outputs (trait_matrix.out_dir): genome_traits_final.tsv, genome_traits_full.tsv (all columns),
###   genome_traits_count_columns.txt (the final traits that are gene counts, not 0/1),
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

# ---- 1b. [NiFe]-hydrogenase subgroup calls (step 9) -> hyd_* columns used by the H2 rules in trait_rules.R ----
# From the 'subgroups' column of hyd_genome_calls.tsv (subgroups of the genome's placed large subunits):
#   hyd_1h            1h                              (atmospheric, high-affinity H2 oxidation)
#   hyd_aerobic_low   1d, 1f, 2a                      (aerobic, low-affinity H2 oxidation)
#   hyd_anaerobic     1a, 1b, 1e, 1i, 1j              (anaerobic respiratory H2 oxidation; 1c left out: in NEON it is
#                                                      mostly in aerobic Acidobacteriota, role not established)
#   hyd_1k            1k                              (methanogen Vho; used in hydrogenotrophic methanogenesis)
# 1g is not used (its bacterial calls are doubtful: the 1g references surround the 1h clade). Genomes not placed get 0.
if (!is.null(cfg$hyd_tree)) {
  hf = file.path(cfg$hyd_tree$work_dir, "hyd_genome_calls.tsv")
  if (!file.exists(hf)) stop("hydrogenase calls not found: ", hf, " (run steps 8-9, or set hyd_tree: null)")
  hyd = read_tsv_plain(hf) %>% dplyr::mutate(id = as.character(genome))
  sg = strsplit(ifelse(is.na(hyd$subgroups), "", as.character(hyd$subgroups)), "[,; ]+")
  has_sg = function(x) as.integer(sapply(sg, function(v) any(v %in% x)))
  hyd = tibble(id = hyd$id, hyd_1h = has_sg("1h"), hyd_aerobic_low = has_sg(c("1d", "1f", "2a")),
               hyd_anaerobic = has_sg(c("1a", "1b", "1e", "1i", "1j")), hyd_1k = has_sg("1k"))
  hcols = c("hyd_1h", "hyd_aerobic_low", "hyd_anaerobic", "hyd_1k")
  m = m %>% dplyr::mutate(id = as.character(id)) %>% dplyr::left_join(hyd, by = "id") %>%
    dplyr::mutate(across(all_of(hcols), ~ tidyr::replace_na(., 0L)))
  message("hydrogenase subgroups (step 9): ", paste(hcols, colSums(m[, hcols]), sep = " ", collapse = ", "))
}

# ---- 1c. DsrAB type calls (step 11) -> dsr_oxidative / dsr_reductive used by the sulfur oxidation and the sulfate /
#      sulfite respiration rules in trait_rules.R ----
# dsr_oxidative = 1 when the genome's DsrA/DsrB place in the oxidative (reverse Dsr) type, dsr_reductive = 1 when they
# place in the reductive type (dsr_genome_calls.tsv, call "oxidative"/"reductive", aLWR >= dsr_tree.min_alwr); genomes
# not placed, or below the aLWR threshold, get 0 in both. (dsr_reductive added 2026-12-18.)
if (!is.null(cfg$dsr_tree)) {
  df = file.path(cfg$dsr_tree$work_dir, "dsr_genome_calls.tsv")
  if (!file.exists(df)) stop("DsrAB calls not found: ", df, " (run steps 10-11, or set dsr_tree: null)")
  min_alwr = cfg$dsr_tree$min_alwr %||% 0.7
  dsr = read_tsv_plain(df) %>%
    dplyr::transmute(id = as.character(genome),
                     dsr_oxidative = as.integer(call == "oxidative" & as.numeric(aLWR) >= min_alwr),
                     dsr_reductive = as.integer(call == "reductive" & as.numeric(aLWR) >= min_alwr))
  m = m %>% dplyr::left_join(dsr, by = "id") %>%
    dplyr::mutate(dsr_oxidative = tidyr::replace_na(dsr_oxidative, 0L), dsr_reductive = tidyr::replace_na(dsr_reductive, 0L))
  message("DsrAB type (step 11): oxidative ", sum(m$dsr_oxidative), ", reductive ", sum(m$dsr_reductive), " genomes")
}

# ---- 1d. CoxL form calls (step 3b) -> coxl_form1 used by the aerobic CO oxidation rule in trait_rules.R ----
# coxl_form1 = 1 when the genome has >= 1 CoxL hit with the form I (CO dehydrogenase) motif. (added 2026-12-18)
if (!is.null(cfg$coxl_forms)) {
  cf = file.path(cfg$coxl_forms$out_dir, "coxl_genome_calls.tsv")
  if (!file.exists(cf)) stop("CoxL form calls not found: ", cf, " (run step 3b, or set coxl_forms: null)")
  cx = read_tsv_plain(cf) %>% dplyr::transmute(id = as.character(genome), coxl_form1 = as.integer(n_form1 > 0))
  m = m %>% dplyr::left_join(cx, by = "id") %>% dplyr::mutate(coxl_form1 = tidyr::replace_na(coxl_form1, 0L))
  message("CoxL form I (step 3b): ", sum(m$coxl_form1), " genomes")
}

# ---- 1e. USC pMMO (step 7) -> pmo_usc used by the atmospheric CH4 oxidation rule in trait_rules.R ----
# pmo_usc = 1 when the genome's CuMMO call is PMO and a subunit places in the USCalpha or USCgamma clade
# (cummo_genome_calls.tsv columns A, B, C). (added 2026-12-18)
if (!is.null(cfg$cummo_tree)) {
  uf = file.path(cfg$cummo_tree$work_dir, "cummo_genome_calls.tsv")
  if (!file.exists(uf)) stop("CuMMO calls not found: ", uf, " (run steps 6-7, or set cummo_tree: null)")
  cu = read.delim(uf, colClasses = "character", na.strings = "")
  usc = cu$genome[cu$call == "PMO" & grepl("USC", paste(cu$A, cu$B, cu$C))]
  m = m %>% dplyr::mutate(pmo_usc = as.integer(id %in% usc))
  message("USC pMMO (step 7): ", sum(m$pmo_usc), " genomes")
}

# ---- 1f. NxrA tree calls (step 15) -> nxr_tree used by the nitrite oxidation rule in trait_rules.R ----
# nxr_tree = 1 when a protein of the genome is placed in a nitrite oxidoreductase group (nxr_genome_calls.tsv column
# nxr). (added 2026-12-18)
if (!is.null(cfg$nxr_tree)) {
  nf = file.path(cfg$nxr_tree$work_dir, "nxr_genome_calls.tsv")
  if (!file.exists(nf)) stop("NxrA tree calls not found: ", nf, " (run steps 14-15, or set nxr_tree: null)")
  nx = read.delim(nf, colClasses = "character")
  m = m %>% dplyr::mutate(nxr_tree = as.integer(id %in% nx$genome[nx$nxr == "1"]))
  message("NxrA tree (step 15): ", sum(m$nxr_tree), " genomes")
}

# ---- 1g. group 4 [NiFe] tree + maturation genes (steps 8-9 with HYD_SECTION=hyd4_tree) -> hyd4_h2, used by the
#      energy-converting H2 evolution rule in trait_rules.R (signed off 2026-12-18) ----
# A genome qualifies when a group 4 large subunit places in hyd4_tree.h2_subgroups (4a-4e; 4f lacks the C-terminal [NiFe]
# motif) and, by hyd4_tree.h2_rule:
#   lineage (in use): >= min_maturation of HypA-F (hyd_maturation.tsv), or fewer when the MAG is below
#                     lineage_max_completeness % complete and another MAG of the same lineage_rank (GTDB family) with a
#                     placement in the same subgroup carries >= min_maturation (missing hyp genes then taken as a gap in
#                     the MAG, not an absence in the lineage)
#   hyp4 (reference):  >= min_maturation of HypA-F, no lineage rescue
#   tree:              placement only
# Without hyd4_tree (null), hyd4_h2 = any hit to the nife-group-4a-g HMM (the previous rule).
G4 = "Hydrogenases__nife-group-4a-g__nife-group-4a-g"
if (!is.null(cfg$hyd4_tree)) {
  h4 = cfg$hyd4_tree; d4 = h4$work_dir
  for (f in c("hyd_genome_calls.tsv", "hyd_maturation.tsv")) if (!file.exists(file.path(d4, f)))
    stop("group 4 tree output not found: ", file.path(d4, f), " (run steps 8-9 with HYD_SECTION=hyd4_tree, or set hyd4_tree: null)")
  gc = read.delim(file.path(d4, "hyd_genome_calls.tsv"), colClasses = "character")
  mat = read.delim(file.path(d4, "hyd_maturation.tsv"), colClasses = "character")
  cp = read.delim(h4$completeness_file, colClasses = "character", check.names = FALSE)
  rank_i = match(h4$lineage_rank %||% "family", c("domain", "phylum", "class", "order", "family", "genus"))
  minm = as.numeric(h4$min_maturation %||% 4); maxc = as.numeric(h4$lineage_max_completeness %||% 70)
  ok_sg = unlist(h4$h2_subgroups)
  g4 = tibble(id = gc$genome,
              sg = lapply(strsplit(ifelse(is.na(gc$subgroups), "", gc$subgroups), "[,; ]+"), function(v) intersect(v, ok_sg)),
              lineage = sapply(strsplit(gc$classification, ";"), function(v) if (length(v) >= rank_i) sub("^[a-z]__", "", v[rank_i]) else ""),
              n_mat = as.numeric(mat$n_maturation[match(gc$genome, mat$genome)]),
              comp = as.numeric(cp[[h4$completeness_col %||% "Completeness"]][match(gc$genome, cp[[h4$completeness_id_col %||% "MAG ID"]])]))
  g4$n_mat[is.na(g4$n_mat)] = 0
  placed = lengths(g4$sg) > 0; full_mat = placed & g4$n_mat >= minm
  rescued = sapply(seq_len(nrow(g4)), function(i) {
    if (!placed[i] || full_mat[i] || g4$lineage[i] == "" || is.na(g4$comp[i]) || g4$comp[i] >= maxc) return(FALSE)
    any(full_mat[-i] & g4$lineage[-i] == g4$lineage[i] & sapply(g4$sg[-i], function(v) any(v %in% g4$sg[[i]])))
  })
  rule4 = h4$h2_rule %||% "lineage"
  g4$h2 = switch(rule4, lineage = full_mat | rescued, hyp4 = full_mat, tree = placed, stop("hyd4_tree.h2_rule: lineage, hyp4 or tree"))
  m = m %>% dplyr::mutate(hyd4_h2 = as.integer(id %in% g4$id[g4$h2]))
  message(sprintf("group 4 H2 evolution (rule %s): %d genomes (placed in %s: %d; >= %g HypA-F: %d; lineage rescue: %d)",
                  rule4, sum(m$hyd4_h2), paste(ok_sg, collapse = "/"), sum(placed), minm, sum(full_mat), sum(rescued & !full_mat)))
} else {
  m = m %>% dplyr::mutate(hyd4_h2 = as.integer((suppressWarnings(as.numeric(.data[[G4]])) > 0) %in% TRUE))
  message("group 4 H2 evolution: hyd4_tree not set, any nife-group-4a-g hit (", sum(m$hyd4_h2), " genomes)")
}

# ---- 2. curated pmo/amo calls ----
AMO = "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation"
PMO = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway"
if (!is.null(t$amopmo_file)) {
  amopmo = read_tsv_plain(t$amopmo_file) %>% dplyr::select(id, all_of(c(AMO, PMO)))
  m = m %>% dplyr::select(-all_of(c(AMO, PMO))) %>% dplyr::left_join(amopmo, by = "id")
  n_miss = sum(!m$id %in% amopmo$id)
  if (n_miss) stop(n_miss, " genomes are not in ", t$amopmo_file, " (it must list every genome, as step 5 writes it)")
  n_na = sum(is.na(m[[AMO]]) | is.na(m[[PMO]]))
  message("pmo/amo calls from ", t$amopmo_file, ": AMO = 1 for ", sum(m[[AMO]] %in% 1), ", PMO = 1 for ",
          sum(m[[PMO]] %in% 1), " genomes")
  if (n_na) warning(n_na, " genomes have no curated AMO/PMO call (NA in ", t$amopmo_file, "); they stay NA in the matrix")
} else message("no amopmo_file: microtrait's ammonia/methane oxidation calls are kept")

# ---- 3. taxonomy and trait redefinitions ----
tax = read_gtdb_taxonomy(unlist(t$taxonomy_files), id_col = t$taxonomy_id_col %||% "user_genome",
                         classification_col = t$taxonomy_classification_col %||% "classification")
tax_cols = colnames(tax)[-1]
message(sprintf("taxonomy for %d of %d genomes", sum(m$id %in% tax$user_genome), nrow(m)))
# ANME lineages (trait_matrix.anme_taxa, GTDB family/order names): reverse methanogenesis, see trait_rules.R (2026-12-18)
anme_taxa = unlist(t$anme_taxa)
last_rank = function(x) sub(".*__", "", ifelse(is.na(x), "", x))
tax = tax %>% dplyr::mutate(anme = as.integer(last_rank(family) %in% anme_taxa | last_rank(order) %in% anme_taxa))
message("ANME (", paste(anme_taxa, collapse = ", "), "): ", sum(tax$anme), " genomes")
full = m %>% dplyr::left_join(tax, by = c("id" = "user_genome")) %>%
  apply_rules(matrix_trait_rules) %>%
  dplyr::rename(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:aerobic methane oxidation pathway` = all_of(PMO)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:hydrogenotrophy from H2/CO2`)

# ---- 3b. relabelling (hierarchy review; added 2026-12-18) ----
# trait_matrix.renames_file: old_name -> new_name. Rules keep the old (internal) names; the full and final matrices
# carry the new ones. Values are unchanged.
if (!is.null(t$renames_file)) {
  rn = read.delim(t$renames_file, check.names = FALSE, quote = "", colClasses = "character")
  miss = setdiff(rn$old_name, colnames(full)); if (length(miss)) stop("renames_file: not in the matrix: ", paste(head(miss, 5), collapse = " | "))
  clash = intersect(rn$new_name, setdiff(colnames(full), rn$old_name)); if (length(clash)) stop("renames_file: new name already used: ", paste(head(clash, 5), collapse = " | "))
  if (anyDuplicated(rn$new_name)) stop("renames_file: duplicated new names")
  names(full)[match(rn$old_name, names(full))] = rn$new_name
  message("relabelled ", nrow(rn), " traits (", t$renames_file, ")")
}

# ---- 4. final matrix ----
final_cols = readLines(t$final_columns_file)
miss = setdiff(final_cols, colnames(full))
if (length(miss)) stop("final columns not in the matrix: ", paste(head(miss, 10), collapse = " | "))
final = full %>% dplyr::select(id, all_of(tax_cols), all_of(final_cols))
write_tsv_plain(final, file.path(t$out_dir, "genome_traits_final.tsv"))
# count traits (gene counts, e.g. transporter genes; any value other than 0/1) stay as counts in the final matrix;
# they are listed in genome_traits_count_columns.txt so they can be analysed separately from the 0/1 traits
is_count = sapply(final_cols, function(cc) any(!is.na(final[[cc]]) & !(final[[cc]] %in% c(0, 1))))
writeLines(final_cols[is_count], file.path(t$out_dir, "genome_traits_count_columns.txt"))
message(sum(is_count), " count traits (listed in genome_traits_count_columns.txt), ", sum(!is_count), " 0/1 traits")
write_tsv_plain(full, file.path(t$out_dir, "genome_traits_full.tsv"))

# ---- 5. with abundance ----
if (!is.null(t$abundance_file)) {
  ab = read_tsv_plain(t$abundance_file)
  names(ab)[1] = "genome"
  ab = ab %>% dplyr::filter(!genome %in% (t$abundance_drop_rows %||% character()))
  # samples where no genome passed the coverage threshold (all 0) stay 0 instead of 0/0 = NaN
  if (isTRUE(t$abundance_renormalize)) ab = ab %>% dplyr::mutate(across(-genome, ~ { s = sum(., na.rm = TRUE); if (s > 0) . / s * 100 else . }))
  wab = ab %>% dplyr::left_join(final, by = c("genome" = "id")) %>%
    dplyr::select(genome, all_of(tax_cols), all_of(final_cols), everything())
  write_tsv_plain(wab, file.path(t$out_dir, "genome_traits_final_wabundance.tsv"))
}
