library(dplyr)
library(stringr)
library(tibble)
base = "/global/homes/u/ukaraoz/ertraits/ersynthesis"

#metadata.file = "/global/homes/u/ukaraoz/ertraits/ersynthesis/data/img/neon-jgi-metadata.txt"
#metadata = read.table(metadata.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>% 
#  dplyr::filter(`analysis_project_id` != "") %>% 
#  dplyr::mutate(cov_data_file = paste0(`analysis_project_id`, ".", `sample_id`, ".pairedMapped_sorted.bam.wGaid.cov"))
#metadata.file = file.path(base, "ersynthesis_metadata.txt")
#metadata = read.table(metadata.file, header = T, check.names = F, comment.char = "", sep = "\t") %>% tibble::as_tibble() %>% dplyr::filter(project == "brodie-neon-Gs0149986")
metadata.file = file.path(base, "gold_metadata.txt")
metadata = read.table(metadata.file, header = T, check.names = F, stringsAsFactors = F, comment.char = "", sep = "\t") %>% tibble::as_tibble() %>% dplyr::filter(dataset == "neon" & taxon_oid_id != "-")

weight.microtrait.bycov <- function(results_file, cov_data_file, sample_id) {
  cov_data = read.table(cov_data_file, stringsAsFactors = F, header = T, sep = "\t") %>% tibble::as_tibble() %>% dplyr::select(c("Ga_id", "Avg_fold"))
  
  feature_matrix = read.table(results_file, stringsAsFactors = F, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()

  if(is.element("<NA>", colnames(feature_matrix))) {
    feature_matrix = feature_matrix %>% dplyr::select(-"<NA>")
  }
  feature_matrix = feature_matrix %>% 
        dplyr::mutate_if(is.factor, ~as.numeric(as.character(.))) %>% 
        dplyr::inner_join(cov_data, by = c("id" = "Ga_id")) %>%
        dplyr::select(c("id", "Avg_fold", everything()))
  feature_matrix_weighted = feature_matrix
  for(c in 3:ncol(feature_matrix)) {
    feature_matrix_weighted[, c] = feature_matrix[, c] * feature_matrix[, "Avg_fold"]
  }
  #a = feature_matrix_weighted %>% dplyr::select(-id) %>% dplyr::summarise_all(sum) 
  #b = feature_matrix %>% dplyr::select(-id) %>% dplyr::summarise_all(sum) 
  # collapse scaffolds
  feature_matrix = feature_matrix %>% 
        dplyr::select(-id, -Avg_fold) %>% 
        dplyr::summarise_all(sum) %>%
        dplyr::mutate(weighted = 0) %>%
        dplyr::mutate(sample_id = as.character(sample_id)) %>%
        dplyr::select(weighted, sample_id, everything())
  feature_matrix_weighted = feature_matrix_weighted %>% 
        dplyr::select(-id, -Avg_fold) %>% 
        dplyr::summarise_all(sum) %>%
        dplyr::mutate(weighted = 1) %>%
        dplyr::mutate(sample_id = as.character(sample_id)) %>%
        dplyr::select(weighted, sample_id, everything())

  result = list()
  result[[1]] = feature_matrix
  result[[2]] = feature_matrix_weighted
  result
}

## adding trait_matrixatgranularity3_amopmobylineage results
covresults_dir = file.path(base, "data/IMG_Data/pairedMapped_sorted.bam.cov")
microtraitresults_dir = "/global/homes/u/ukaraoz/ertraits/ersynthesis/amopmo_resolvebytaxonomy"
objects = c("trait_matrixatgranularity3_amopmobylineage")
ncores = 20
for(o in 1:length(objects)) {
  assign(paste0(objects[o], ".list"), list())
  temp = parallel::mclapply(1:nrow(metadata),
    function(r) {
      sample_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`sample-id2`)
      Ga = metadata %>% dplyr::slice(r) %>% dplyr::pull(`gold-analysis_project_id`)
      taxon_oid_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`taxon_oid_id`)
  
      cat("Processing ", r, " ", objects[o], " ", taxon_oid_id, "\n")
    
      cov_data_file = file.path(covresults_dir, paste0(Ga, ".", sample_id, ".pairedMapped_sorted.bam.wGaid.cov"))
      object_file = file.path(microtraitresults_dir, paste0(taxon_oid_id, ".", objects[o], ".xls"))
      if(!file.exists(cov_data_file)) {
        cat(cov_data_file, " is missing.", "\n")
      }
      if(!file.exists(object_file)) {
        cat(object_file, " is missing.", "\n")
      }
      returnList = weight.microtrait.bycov(object_file, cov_data_file, taxon_oid_id)
      returnList
    }, mc.cores = ncores)
  temp1 = do.call(bind_rows, temp)
  trait_matrixatgranularity3_amopmobylineage_unweighted = temp1 %>% dplyr::filter(weighted == 0) %>% dplyr::select(-weighted)
  trait_matrixatgranularity3_amopmobylineage_weighted = temp1 %>% dplyr::filter(weighted == 1) %>% dplyr::select(-weighted)
}
assign("results", list())
results$trait_matrixatgranularity3_amopmobylineage_unweighted = trait_matrixatgranularity3_amopmobylineage_unweighted
results$trait_matrixatgranularity3_amopmobylineage_weighted = trait_matrixatgranularity3_amopmobylineage_weighted
saveRDS(results, file.path(base, "results/microtrait-amopmobylineage-weighted_unweigthed.rds"))


#base = "/Users/ukaraoz/Work/EastRiver/synthesis"
#microtraitresults_dir = file.path(base, "1/results/microtrait")
covresults_dir = file.path(base, "data/IMG_Data/pairedMapped_sorted.bam.cov")
microtraitresults_dir = file.path(base, "results/microtrait")
#microtraitresults_dir = "/global/homes/u/ukaraoz/ertraits/ersynthesis/results/annotation/microtrait/genomeset_results"
#weightbycov.todo = read.table("/global/homes/u/ukaraoz/ertraits/ersynthesis/results/annotation/microtrait/weightbycov.todo", sep = "\t")[,1]

#genomeset_results_files = list.files(microtraitresults_dir, full.names = T, pattern = ".microtraitresults.rds")
#cov_data_dir = "/global/homes/u/ukaraoz/ertraits/ersynthesis/data/img/neon/all/pairedMapped_sorted.bam.cov"

objects = c("hmm_matrix", "rule_matrix", "trait_matrixatgranularity3")

ncores = 20
for(o in 1:length(objects)) {
  assign(paste0(objects[o], ".list"), list())
  temp = parallel::mclapply(1:nrow(metadata),
    function(r) {
      sample_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`sample-id2`)
      Ga = metadata %>% dplyr::slice(r) %>% dplyr::pull(`gold-analysis_project_id`)
      taxon_oid_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`taxon_oid_id`)
  
      cat("Processing ", r, " ", objects[o], " ", taxon_oid_id, "\n")
    
      cov_data_file = file.path(covresults_dir, paste0(Ga, ".", sample_id, ".pairedMapped_sorted.bam.wGaid.cov"))
      object_file = file.path(microtraitresults_dir, paste0(taxon_oid_id, ".", objects[o], ".xls"))
      if(!file.exists(cov_data_file)) {
        cat(cov_data_file, " is missing.", "\n")
      }
      if(!file.exists(object_file)) {
        cat(object_file, " is missing.", "\n")
      }
      returnList = weight.microtrait.bycov(object_file, cov_data_file, taxon_oid_id)
      returnList
    }, mc.cores = ncores)
  temp1 = do.call(bind_rows, temp)
  rule_matrix_unweighted = temp1[[1]]
  rule_matrix_weighted = temp1[[2]]
}
assign("results", list())
results$hmm_matrix_unweighted = hmm_matrix_unweighted
results$hmm_matrix_weighted = hmm_matrix_weighted
results$rule_matrix_unweighted = rule_matrix_unweighted
results$rule_matrix_weighted = rule_matrix_weighted
results$trait_matrixatgranularity3_unweighted = trait_matrixatgranularity3_unweighted
results$trait_matrixatgranularity3_weighted = trait_matrixatgranularity3_weighted
saveRDS(results, file.path(base, "results/microtrait-weighted_unweigthed.rds"))




# local
base = "/Users/ukaraoz/Work/EastRiver/synthesis/1"
ersynthesis_metadata = read.table(file.path(base, "ersynthesis_metadata.txt"), header = T, check.names = F, comment.char = "", sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::select(-c(file, project, modality, sample, Ga, Gb, 
                   `QC_and_Genome_Assembly.Filtered Data`, `QC_and_Genome_Assembly.Filtered Data.bp`,
                   `QC_and_Genome_Assembly.Filtered Data.bp_total`, `QC_and_Genome_Assembly.Filtered Data.Gbp_total`,
                    vegetation_stream, vegetation, meander_stream, snowpit, `flooded/drained`))
 
microtraitweighted_unweigthed = readRDS(file.path(base, "results/microtrait-weighted_unweigthed.rds"))
objects = c("hmm_matrix", "rule_matrix", "trait_matrixatgranularity3")
for(o in 1:length(objects)) {
  matrix_weighted = microtraitweighted_unweigthed[[paste0(objects[o], "_weighted")]] %>% dplyr::select(-weighted)
  matrix_weighted = matrix_weighted %>%
    dplyr::left_join(ersynthesis_metadata, by = c("sample_id" = "taxon-oid_ggkbase"))                     
  outfile = file.path(base, "results", paste0("neon-microtrait-", objects[o], "_weighted.txt"))
  write.table(matrix_weighted %>% as.data.frame(), outfile, sep = "\t", quote = F, row.names = F, col.names = T)
}

source("/Users/ukaraoz/Work/EastRiver/synthesis/1/scripts/neon_microtrait_utils.R")
selected_traitsrulesgenes = select_traitsrulesgenes()
Ngenes_rules_traits = c(selected_traitsrulesgenes$nitrogen_traits, 
                        selected_traitsrulesgenes$nitrogen_rules, 
                        selected_traitsrulesgenes$nitrogen_genes)
trait_matrixatgranularity3_weighted = microtraitweighted_unweigthed[[paste0("trait_matrixatgranularity3", "_weighted")]] %>% dplyr::select(-weighted)
rule_matrix_weighted = microtraitweighted_unweigthed[[paste0("rule_matrix", "_weighted")]] %>% dplyr::select(-weighted)
hmm_matrix_weighted = microtraitweighted_unweigthed[[paste0("hmm_matrix", "_weighted")]] %>% dplyr::select(-weighted)

nitrogen_rules_genes = trait_matrixatgranularity3_weighted %>% 
  dplyr::left_join(rule_matrix_weighted, by = c("sample_id" = "sample_id"), suffix = c("", ".y")) %>% 
  dplyr::left_join(hmm_matrix_weighted, by = c("sample_id" = "sample_id"), suffix = c("", ".y")) %>% 
  dplyr::select(c("sample_id", Ngenes_rules_traits)) %>%
  dplyr::rename(`denitrification:nitrate to nitrite:narGHI_or` = narGHI_or) %>%
  dplyr::rename(`denitrification:nitrate to nitrite:napAB_or` = napAB_or) %>%
  dplyr::rename(`denitrification:nitrite to nitric oxide:nirSK_or` = nirSK_or) %>%
  dplyr::rename(`denitrification:nitric oxide to nitrous oxide:norBC_or` = norBC_or) %>%
  dplyr::rename(`denitrification:nitric oxide to nitrous oxide:norVW_or` = norVW_or) %>%
  dplyr::rename(`denitrification:nitrous oxide to dinitrogen:nosZ` = nosZ) %>%
  dplyr::rename(`nitrogen fixation:dinitrogen->ammonia_key` = `dinitrogen->ammonia_key`) %>%
  dplyr::rename(`ammonia oxidation:pmoamoABC_or` = pmoamoABC_or) %>%
  dplyr::rename(`ammonia oxidation:hydroxylamine->nitrite` = hao) %>%
  dplyr::rename(`dissimilatory nitrite reduction:nirB` = nirB) %>%                                    
  dplyr::rename(`dissimilatory nitrite reduction:nirD` = nirD) %>%                                     
  dplyr::rename(`dissimilatory nitrite reduction:nrfA` = nrfA) %>%                                     
  dplyr::rename(`dissimilatory nitrite reduction:nrfH` = nrfH) %>%                                     
  dplyr::rename(`anammox:to hydrazine:hzsA` = hzsA) %>%                                     
  dplyr::rename(`anammox:to hydrazine:hzsB` = hzsB) %>%                                     
  dplyr::rename(`anammox:to hydrazine:hzsC` = hzsC) %>%                                     
  dplyr::rename(`anammox:to dinitrogen:hdh` = hdh) %>%                                      
  dplyr::rename(`ammonia assimilation to aspartate:glutamine to aspartate` = `glutamine to aspartate`) %>%    
  dplyr::rename(`amide transporter:amiS` = amiS) %>%                                      
  dplyr::rename(`ammonium transporter:amt` = amt) %>%                                        
  dplyr::rename(`nitrate;nitrite transporter:nrtA` = nrtA) %>%  
  dplyr::rename(`nitrate;nitrite transporter:nrtB` = nrtB) %>%  
  dplyr::rename(`nitrate;nitrite transporter:nrtC` = nrtC) %>%  
  dplyr::rename(`nitrate;nitrite transporter:nrtD` = nrtD) %>%  
  dplyr::rename(`nitrogen regulatory:ptsP` = ptsP) %>%  
  dplyr::rename(`nitrogen regulatory:ptsO` = ptsO) %>%  
  dplyr::rename(`nitrogen regulatory:ntrEIIA` = ntrEIIA) %>%  
  dplyr::rename(`urea transporter:urtB` = urtB) %>%  
  dplyr::rename(`urea transporter:urtD` = urtD) %>%  
  dplyr::rename(`urea transporter:urtE` = urtE) %>%  
  dplyr::rename(`urea transporter:urtA` = urtA) %>%  
  dplyr::rename(`urea transporter:urtC` = urtC) %>%  
  dplyr::rename(`urea transporter:utp`= utp) %>%  
  dplyr::rename(`uric acid transporter:pucJ` = pucJ)
nitrogen_focused = nitrogen_rules_genes %>%
    dplyr::left_join(ersynthesis_metadata, by = c("sample_id" = "taxon-oid_ggkbase"))                     
outfile = file.path(base, "results", paste0("neon-microtrait-", "nitrogen_focused", "_weighted.txt"))
write.table(nitrogen_focused %>% as.data.frame(), outfile, sep = "\t", quote = F, row.names = F, col.names = T)









###### OBSOLETE #########
for(o in 1:length(objects)) {
  assign(paste0(objects[o], ".list"), list())
  for(r in 1:nrow(metadata)) {
    sample_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`sample-id2`)
    Ga = metadata %>% dplyr::slice(r) %>% dplyr::pull(`gold-analysis_project_id`)
    taxon_oid_id = metadata %>% dplyr::slice(r) %>% dplyr::pull(`taxon_oid_id`)

    cat("Processing ", r, " ", objects[o], " ", taxon_oid_id, "\n")
  
    cov_data_file = file.path(covresults_dir, paste0(Ga, ".", sample_id, ".pairedMapped_sorted.bam.wGaid.cov"))
    object_file = file.path(microtraitresults_dir, paste0(taxon_oid_id, ".", objects[o], ".xls"))
    if(!file.exists(cov_data_file)) {
      cat(cov_data_file, " is missing.", "\n")
    }
    if(!file.exists(object_file)) {
      cat(object_file, " is missing.", "\n")
    }
    result = weight.microtrait.bycov(object_file, cov_data_file, taxon_oid_id)
    if(objects == "hmm_matrix") { hmm_matrix.list[[r]] = result }
    if(objects == "rule_matrix") { rule_matrix.list[[r]] = result }
    if(objects == "trait_matrixatgranularity3") { trait_matrixatgranularity3.list[[r]] = result }
    outfile = file.path(microtraitresults_dir, paste0(taxon_oid_id, ".", objects[o], ".sum.txt"))
    write.table(do.call(bind_rows, result) %>% as.data.frame(), outfile, sep = "\t", quote = F, row.names = F, col.names = T)
  }
}



#microtrait_domtblout_file = file.path("/global/homes/u/ukaraoz/cscratch/ertraits/ersynthesis/data/IMG_Data/taxon_id/3300042983.a.gte1kb.fna.split", "3300042983.a.gte1kb.part-00012.microtrait.domtblout")
#microtrait_domtblout <- microtrait:::read.domtblout(microtrait_domtblout_file)
#microtrait_domtblout %>%
#    microtrait:::filter.bycoverage.domtblout(cov_by = "gene", 80)
###########################
for(i in 1:length(objects)) {
#for(i in 231:234) {
  taxon_oid_temp = as.numeric(sub(".microtraitresults.rds", "", basename(genomeset_results_files[i])))
  cov_data_file = file.path(cov_data_dir, metadata %>% dplyr::filter(taxon_oid == taxon_oid_temp) %>% dplyr::pull(cov_data_file))
  outfile = sub("microtraitresults.rds", "microtraitresults.covweigthed.rds", genomeset_results_files[i])
  if(!file.exists(outfile)) {
    cat(i, "\n")
    genomeset_results_covweigthed = weight.microtrait.bycov(genomeset_results_files[i], cov_data_file)
    saveRDS(genomeset_results_covweigthed, outfile)
  }
}



weight.microtrait.bycov.obs <- function(genomeset_results_file, cov_data_file) {
   cov_data = read.table(cov_data_file, header = T, sep = "\t") %>% tibble::as_tibble() %>% dplyr::select(c("Ga_id", "Avg_fold"))
   genomeset_results = readRDS(genomeset_results_file)

   objects = c("trait_matrixatgranularity1", "trait_matrixatgranularity2", "trait_matrixatgranularity3", "hmm_matrix", "rule_matrix")
   
   temp = genomeset_results[[objects[i]]] %>% as.data.frame()
   for(i in 1:length(objects)) {
      feature_matrix = genomeset_results[[objects[i]]] %>% 
        dplyr::mutate_if(is.factor, ~as.numeric(as.character(.))) %>% 
        dplyr::inner_join(cov_data, by = c("id" = "Ga_id")) %>%
        dplyr::select(c("id", "Avg_fold", everything()))
      
      for(c in 3:ncol(feature_matrix)) {
         feature_matrix[, c] = feature_matrix[, c] * feature_matrix[, "Avg_fold"]
      }
   
      Ga_id = feature_matrix %>% dplyr::select(id) %>% mutate(id = stringr::str_replace(id, "_.*", "")) %>% dplyr::distinct() %>% pull
      feature_matrix_sums = feature_matrix %>% select(-c(id, Avg_fold)) %>%
         dplyr::summarise(across(everything(), ~ sum(.))) %>% 
         tibble::add_column(Ga_id = Ga_id) %>%
         dplyr::select(`Ga_id`, everything())
      assign(paste0(objects[i], "_sums"), feature_matrix_sums)
   }
   genomeset_results_covweigthed = list(trait_matrixatgranularity1_sums = trait_matrixatgranularity1_sums,
                                        trait_matrixatgranularity2_sums = trait_matrixatgranularity2_sums,
                                        trait_matrixatgranularity3_sums = trait_matrixatgranularity3_sums,
                                        hmm_matrix_sums = hmm_matrix_sums,
                                        rule_matrix_sums = rule_matrix_sums)
   genomeset_results_covweigthed
}

