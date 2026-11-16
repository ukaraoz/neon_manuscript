cd /global/homes/u/ukaraoz/cscratch/ertraits_synthesis_allbins
conda activate R
R

library(microtrait)
library(dplyr)
library(parallel)

base = "/global/homes/u/ukaraoz/m4915/ersynthesis/results/all-binning"
outbase = "/global/homes/u/ukaraoz/m4915/ersynthesis/results/all-binning/microtrait"
outdir = file.path(outbase, "pooled_bins_comp50cont25_wneoncoassembly_isolates")
#outdir = file.path(outbase, "ER_isolates")
fa_base = file.path(base, "pooled_bins_comp50cont25_wneoncoassembly")
count_rds = FALSE

#genome_ids_all = sub(".fa", "", read.table(file.path(base, "pooled_bins_comp50cont25_wneoncoassembly.ids.txt"), header = F, check.names = F, stringsAsFactors = F, sep = "\t")[,1])
#genome_ids_all = sub(".fa", "", read.table(file.path(base, "ER_isolates.ids.txt"), header = F, check.names = F, stringsAsFactors = F, sep = "\t")[,1])
genome_ids_all = sub(".fa", "", read.table(file.path(base, "missing.ids.txt"), header = F, check.names = F, stringsAsFactors = F, sep = "\t")[,1])

rds_done = sub(".microtrait.rds", "", list.files(outdir, pattern = "rds$"))
genome_ids_todo = setdiff(genome_ids_all, rds_done)
genome_files = file.path(fa_base, paste0(genome_ids_todo, ".fa"))
parallel::mclapply(1:length(genome_files),
                   function(i) {
                      returnList = extract.traits(genome_files[i],
                                                  outdir,
                                                  optimalT_predict = T, 
                                                  save_tempfiles = T, 
                                                  type = "genomic", mode = "meta")
                      returnList
                    },
                   mc.cores = 180)

rds_files = list.files(outdir, pattern = "rds$", full.names = T)

genomeset_results = microtrait::make.genomeset.results(rds_files = rds_files,
                                                         ids = sub(".microtrait.rds", "", basename(rds_files)),
                                                         growthrate = T, optimumT = T,
                                                         ncores = 100)
datatables_directory = "/global/homes/u/ukaraoz/m4915/ersynthesis/results/all-binning/microtrait/"
trait_matrixatgranularity3 = genomeset_results[["trait_matrixatgranularity3"]]
objects = c("trait_matrixatgranularity1", "trait_matrixatgranularity2", "trait_matrixatgranularity3", "hmm_matrix", "rule_matrix")
for(o in 1:length(objects)) {
  towrite = genomeset_results[[objects[o]]]
  write.table(towrite,
              file = file.path(datatables_directory, paste0(objects[o], ".txt")),
              row.names = F, col.names = T, sep = "\t", quote = F)
}

make.genomeset.results <- function(rds_files, ids = NULL, out_dir, datasetid, ncores) {
  message("Synthesizing traits at granularity 1")
  trait_matrixatgranularity1 = combine.results(rds_files, type = "trait_atgranularity1", ids = ids, ncores = ncores) %>% tibble::as_tibble()
  write.table(trait_matrixatgranularity1,
                file = file.path(out_dir, paste0(datasetid, ".", "trait_matrixatgranularity1", ".xls")),
                row.names = F, col.names = T, sep = "\t", quote = F)

  message("Synthesizing traits at granularity 2")
  trait_matrixatgranularity2 = combine.results(rds_files, type = "trait_atgranularity2", ids = ids, ncores = ncores) %>% tibble::as_tibble()
  write.table(trait_matrixatgranularity2,
                file = file.path(out_dir, paste0(datasetid, ".", "trait_matrixatgranularity2", ".xls")),
                row.names = F, col.names = T, sep = "\t", quote = F)


  message("Synthesizing traits at granularity 3")
  trait_matrixatgranularity3 = combine.results(rds_files, type = "trait_atgranularity3", ids = ids, ncores = ncores) %>% tibble::as_tibble()
  write.table(trait_matrixatgranularity3,
                file = file.path(out_dir, paste0(datasetid, ".", "trait_matrixatgranularity3", ".xls")),
                row.names = F, col.names = T, sep = "\t", quote = F)

  message("Synthesizing hmms results")
  hmm_matrix = combine.results(rds_files, type = "gene", ids = ids, ncores = ncores) %>% tibble::as_tibble()
  write.table(hmm_matrix,
                file = file.path(out_dir, paste0(datasetid, ".", "hmm_matrix", ".xls")),
                row.names = F, col.names = T, sep = "\t", quote = F)


  message("Synthesizing rule assertions")
  rule_matrix = combine.results(rds_files, type = "rule", ids = ids, ncores = ncores) %>% tibble::as_tibble()
  write.table(rule_matrix,
              file = file.path(out_dir, paste0(datasetid, ".", "rule_matrix", ".xls")),
              row.names = F, col.names = T, sep = "\t", quote = F)
  #genomeset_results = list(rule_matrix = rule_matrix)
  genomeset_results = list(trait_matrixatgranularity1 = trait_matrixatgranularity1,
                           trait_matrixatgranularity2 = trait_matrixatgranularity2,
                           trait_matrixatgranularity3 = trait_matrixatgranularity3,
                           hmm_matrix = hmm_matrix,
                           rule_matrix = rule_matrix)
  genomeset_results
}

combine.results <- function(rds_files, ids = NULL, type, ncores = 1) {
  # reminder for "foreach" way to parallelize
  # rds_files = unlist(purrr::map_depth(results, 1, "rds_file"))
  if (is.null(ids)) {
    ids = sub("\\..*", "", sub(".rds", "", basename(rds_files)), perl = T)
  }
  #cl <- parallel::makeCluster(ncores)
  cl <- parallel::makeCluster(ncores, type="FORK")
  doParallel::registerDoParallel(cl)
  #results_rowbinded = foreach(i = 1:length(rds_files), .packages = c("dplyr", "tibble"), .combine = "rbind") %dopar% {
  #results_rowbinded = foreach(i = 1:length(rds_files), .combine = "rbind") %dopar% {
  results_rowbinded = foreach(i = 1:length(rds_files), .packages = c("dplyr", "tibble")) %dopar% {
    microtrait::fetch.results(rds_files[i], ids[i], type = type)
  }
  results_rowbinded = dplyr::bind_rows(results_rowbinded) %>% tibble::as_tibble()
  #results_rowbinded = results_rowbinded %>% tibble::as_tibble()
  results_matrix = switch(type,
    trait_atgranularity1 = {results_rowbinded %>% tidyr::spread(`microtrait_trait-name`, `microtrait_trait-value`)},
    trait_atgranularity2 = {results_rowbinded %>% tidyr::spread(`microtrait_trait-name`, `microtrait_trait-value`)},
    trait_atgranularity3 = {results_rowbinded %>% tidyr::spread(`microtrait_trait-name`, `microtrait_trait-value`)},
    # distinct() needed here, multiple hits/genome
    # drop=FALSE to add columns for undetected hmms
    gene = {results_rowbinded %>% tibble::add_column(n = factor(1, levels = c(0,1), ordered = T)) %>% distinct() %>% tidyr::spread(hmm, n, drop = FALSE, fill = 0)},
    rule = {results_rowbinded %>% tidyr::spread(`microtrait_rule-name`, `microtrait_rule-asserted`)}
  )
  rm(results_rowbinded)
  parallel::stopCluster(cl)
  # todo: NULLify rownames earlier
  row.names(results_matrix) = NULL
  results_matrix
}

