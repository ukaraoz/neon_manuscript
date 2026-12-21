### Step 3: additional-HMM hits -> genome x HMM hit table and the traits defined from it.
### Replaces scripts/hmmhits2traits.R.
###   input   additional_hmms.domtblout_dir   one <genome><domtblout_suffix> per genome (step 2)
###           additional_hmms.names_file      all HMM names in the HMM file (columns for HMMs without hits)
###           additional_hmms.info_file       HMM descriptions; 'hmm' -> 'column_header' renames the hit columns
###   output  additional_hmms.out_file        genome x (renamed HMM hit counts + traits of trait_rules.R)
### A gene is detected with microtrait's detect.genes.fromdomtblout (trusted cutoffs were applied by hmmsearch
### --cut_tc; the alignment must cover >= cov_threshold % of the HMM).
### Usage: Rscript 03_hmmhits2traits.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R")); source(file.path(here, "trait_rules.R"))
suppressPackageStartupMessages(library(microtrait))
cfg = config_arg(); a = cfg$additional_hmms

# ---- detected genes per genome ----
files = list.files(a$domtblout_dir, pattern = paste0(gsub(".", "\\.", a$domtblout_suffix, fixed = TRUE), "$"), full.names = TRUE)
if (!length(files)) stop("no *", a$domtblout_suffix, " files in ", a$domtblout_dir)
message(length(files), " domtblout files")
detected = parallel::mclapply(files, function(f) {
  hits = microtrait:::detect.genes.fromdomtblout(microtrait:::read.domtblout(f), cov_threshold = a$cov_threshold)
  cbind(id = sub(a$domtblout_suffix, "", basename(f), fixed = TRUE), hits)
}, mc.cores = a$ncores %||% 1)
detected = do.call("rbind", detected)

# ---- genome x HMM hit counts (every HMM of the names file is a column, 0 if never hit) ----
hmm_names = readLines(a$names_file)
hits = detected %>%
  dplyr::select(id, hmm_name) %>%
  dplyr::count(id, hmm_name, name = "count") %>%
  dplyr::mutate(hmm_name = factor(hmm_name, levels = hmm_names)) %>%
  tidyr::pivot_wider(names_from = hmm_name, values_from = count, values_fill = 0, names_expand = TRUE)
# genomes without any hit
missing = setdiff(sub(a$domtblout_suffix, "", basename(files), fixed = TRUE), hits$id)
if (length(missing)) hits = bind_rows(hits, tibble(id = missing)) %>% mutate(across(-id, ~ tidyr::replace_na(., 0)))

# ---- rename HMM columns to their descriptive column headers ----
info = read.delim(a$info_file, check.names = FALSE, quote = "", colClasses = "character", na.strings = "") %>%
  dplyr::filter(class1 != "redundant-remove later" & class1 != "placeholder") %>%
  dplyr::filter(!is.na(column_header), hmm %in% colnames(hits))
hits = hits %>% dplyr::rename(!!!setNames(info$hmm, info$column_header))

# ---- traits ----
out = apply_rules(hits, additional_trait_rules) %>% dplyr::select(id, everything())
write_tsv_plain(out, a$out_file)
message(sprintf("%d genomes, %d HMM columns, %d traits", nrow(out), ncol(hits) - 1, length(additional_trait_rules)))
