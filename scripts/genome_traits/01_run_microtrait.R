### Step 1: microtrait on every genome, then genome x trait / HMM / rule matrices.
### Replaces scripts/bins_run.microtrait.R.
###   input   genomes.fasta_dir (+ fasta_ext), optionally genomes.ids_file
###   output  microtrait.per_genome_dir: <id>.microtrait.rds and, with save_tempfiles, <id>.prodigal.faa (used by step 2)
###           microtrait.tables_dir: trait_matrixatgranularity1/2/3.txt, hmm_matrix.txt, rule_matrix.txt
### Genomes with an existing .rds are skipped, so the script can be rerun after an interruption.
### Usage (Perlmutter, R env with microtrait): Rscript 01_run_microtrait.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
suppressPackageStartupMessages({ library(microtrait); library(parallel) })
cfg = config_arg(); g = cfg$genomes; mt = cfg$microtrait
dir.create(mt$per_genome_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(mt$tables_dir, recursive = TRUE, showWarnings = FALSE)

ids = genome_ids(cfg)
done = sub("\\.microtrait\\.rds$", "", list.files(mt$per_genome_dir, pattern = "\\.microtrait\\.rds$"))
todo = setdiff(ids, done)
message(sprintf("%d genomes: %d done, %d to run on %d cores", length(ids), length(intersect(ids, done)), length(todo), mt$ncores_extract))

# ---- per-genome trait extraction ----
if (length(todo)) {
  res = parallel::mclapply(todo, function(id) {
    tryCatch({
      microtrait::extract.traits(file.path(g$fasta_dir, paste0(id, g$fasta_ext)), mt$per_genome_dir,
                                 optimalT_predict = mt$optimalT_predict, save_tempfiles = mt$save_tempfiles,
                                 type = mt$type, mode = mt$mode)
      "ok"
    }, error = function(e) conditionMessage(e))
  }, mc.cores = mt$ncores_extract)
  failed = todo[unlist(res) != "ok"]
  if (length(failed)) {
    writeLines(failed, file.path(mt$tables_dir, "failed_ids.txt"))
    warning(length(failed), " genomes failed, listed in ", file.path(mt$tables_dir, "failed_ids.txt"))
  }
}

# ---- genome x trait/HMM/rule matrices ----
rds = file.path(mt$per_genome_dir, paste0(ids, ".microtrait.rds"))
rds = rds[file.exists(rds)]
message("combining ", length(rds), " genomes")
rds_ids = sub("\\.microtrait\\.rds$", "", basename(rds))
# Growth rate is added here, not by make.genomeset.results: microtrait stores no growth rate for a genome without
# ribosomal protein hits, and make.genomeset.results then stops. Such genomes get mingentime = NA; all their other
# results are kept.
res = microtrait::make.genomeset.results(rds_files = rds, ids = rds_ids,
                                         growthrate = FALSE, optimumT = mt$optimalT_predict, ncores = mt$ncores_combine)
# make.genomeset.results leaves genomes without any microtrait HMM hit out of hmm_matrix: add them back with 0 for
# every HMM (not detected), with genome_length/optimumT from the trait table, so every table has every genome.
meta_cols = intersect(c("genome_length", "optimumT"), colnames(res$hmm_matrix))
hmm_cols = setdiff(colnames(res$hmm_matrix), c("id", meta_cols))
no_hits = setdiff(rds_ids, res$hmm_matrix$id)
res$hmm_matrix = res$hmm_matrix %>% dplyr::mutate(across(all_of(hmm_cols), ~ as.integer(as.character(.))))
if (length(no_hits)) {
  message(length(no_hits), " genomes without any microtrait HMM hit: added to hmm_matrix with all HMMs = 0")
  add = res$trait_matrixatgranularity1 %>% dplyr::filter(id %in% no_hits) %>% dplyr::select(id, all_of(meta_cols))
  for (h in hmm_cols) add[[h]] = 0L
  res$hmm_matrix = dplyr::bind_rows(res$hmm_matrix, add[, colnames(res$hmm_matrix)])
}
res$hmm_matrix = res$hmm_matrix %>% dplyr::arrange(match(id, rds_ids))
if (isTRUE(mt$growthrate)) {
  gt = parallel::mclapply(rds, function(f) { v = readRDS(f)$growthrate_d; if (length(v) == 1) as.numeric(v) else NA_real_ },
                          mc.cores = mt$ncores_combine)
  gt = tibble(id = rds_ids, mingentime = unlist(gt))
  no_gt = gt$id[is.na(gt$mingentime)]
  if (length(no_gt)) {
    writeLines(no_gt, file.path(mt$tables_dir, "no_growthrate_ids.txt"))
    message(length(no_gt), " genomes without a growth rate (mingentime = NA), listed in ",
            file.path(mt$tables_dir, "no_growthrate_ids.txt"))
  }
  # same column position as make.genomeset.results(growthrate = TRUE): after genome_length, before optimumT
  res = lapply(res, function(x) x %>% dplyr::left_join(gt, by = "id") %>% dplyr::relocate(mingentime, .after = genome_length))
}
for (o in c("trait_matrixatgranularity1", "trait_matrixatgranularity2", "trait_matrixatgranularity3", "hmm_matrix", "rule_matrix"))
  write_tsv_plain(res[[o]], file.path(mt$tables_dir, paste0(o, ".txt")))
