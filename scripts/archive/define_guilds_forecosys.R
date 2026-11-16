library(dplyr)

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
outdir = file.path(base, "scripts/neon_manuscript/results")
source(file.path(base, "scripts/misc.R"))

# list of dereplicated genome ids: 907 medium/high quality genomes
neon_derep_genomeids = read.table(file.path(base, "results/neon-dastool_bins.dRep_comp50cont10.ids.txt"),
                                  check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()

# read taxonomy
mags_taxonomy.file = file.path(base, "results/neon_dastool_bins_gtdb.txt")
mags_taxonomy = read.table(mags_taxonomy.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::select(user_genome, classification) %>%
  dplyr::rename(`mag-id` = user_genome)

# read trait predictions
mags_microtrait_hmm_matrix.file = file.path(base, "results/bins_microtrait/neon.hmm_matrix.txt")
mags_microtrait_rules_matrix.file = file.path(base, "results/bins_microtrait/neon.rule_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(base, "results/bins_microtrait/neon.trait_matrixatgranularity3.final.txt")

mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>% dplyr::select(-c("length", "mgt","ogt"))
mags_microtrait_rules_matrix = read.table(mags_microtrait_rules_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>% dplyr::select(-c("length", "mgt","ogt"))
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::select(-c("img-taxon-oid", "SampleSiteCode", "QC_and_Genome_Assembly.Filtered Data"))

# select traits
selected_traitsrulesgenes = select_traitsrulesgenes()
select_traits = selected_traitsrulesgenes[["select_traits"]]
select_rules = selected_traitsrulesgenes[["select_rules"]]
select_genes = selected_traitsrulesgenes[["select_genes"]]

dplyr::filter(`mag-id` %in% neon_derep_genomeids_intree)

ecosysguilds = c("ETC", "heterotroph", "fermentation", "denitrification", "ammonia_oxidation", "nitrite_oxidation", 
                 "nitrogenfixation", "aerobic_diazotroph", "anaerobic_diazotroph", "methane_oxidation", 
                 "acetoclastic_methanogenesis", "hydrogenotrophic_methanogenesis", "noETC", "heterotroph_withETC")

genome2ecosysguilds = neon_derep_genomeids %>%
  dplyr::left_join(mags_microtrait_matrixatgranularity3, by = c("id" = "mag-id")) %>% 
  dplyr::left_join(mags_microtrait_rules_matrix, by = c("id" = "id")) %>% 
  dplyr::left_join(mags_microtrait_hmm_matrix, by = c("id" = "id")) %>%
  dplyr::mutate(ETC = 
                  case_when((get(selected_traitsrulesgenes[["ETC_traits"]][1])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][2])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][3])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][4])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(heterotroph = 
                  case_when((get(selected_traitsrulesgenes[["heterotrophic_traits"]][1])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][2])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][3])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][4])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][5])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][6])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][7])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][8])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][9])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][10])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][11])==1|
                               get(selected_traitsrulesgenes[["heterotrophic_traits"]][12])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(fermentation = 
                  case_when((get(selected_traitsrulesgenes[["fermentation_traits"]][1])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][2])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][3])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][4])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][5])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][6])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][7])==1|
                               get(selected_traitsrulesgenes[["fermentation_traits"]][8])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(denitrification = 
                  case_when((get(selected_traitsrulesgenes[["denitrification_traits"]][1])==1|
                             get(selected_traitsrulesgenes[["denitrification_traits"]][2])==1|
                             get(selected_traitsrulesgenes[["denitrification_traits"]][3])==1|
                             get(selected_traitsrulesgenes[["denitrification_traits"]][4])==1)~as.integer(1), TRUE~as.integer(0)),
                ammonia_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["NH4_NO2_oxidation_traits"]][1])==1)~as.integer(1), TRUE~as.integer(0)),
                nitrite_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["NH4_NO2_oxidation_traits"]][2])==1)~as.integer(1), TRUE~as.integer(0)),
                nitrogenfixation = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1)~as.integer(1), TRUE~as.integer(0)),
                aerobic_diazotroph = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1&
                               ETC==1)~as.integer(1), TRUE~as.integer(0)),
                anaerobic_diazotroph = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1&
                               ETC==0)~as.integer(1), TRUE~as.integer(0)),
                methane_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["methanemethanoloxidation_traits"]][1])==1&
                               ETC==1)~as.integer(1), TRUE~as.integer(0)),
                acetoclastic_methanogenesis = 
                  case_when((get(selected_traitsrulesgenes[["acetoclasticmethanogenesis_traits"]][1])==1&
                               (mcrA==1|mcrB==1|mcrG==1))~as.integer(1), TRUE~as.integer(0)),
                hydrogenotrophic_methanogenesis = 
                  case_when((get(selected_traitsrulesgenes[["hydrogenotrophicmethanogenesis_traits"]][1])==1&
                               (mcrA==1|mcrB==1|mcrG==1))~as.integer(1), TRUE~as.integer(0)),
                noETC = 
                  case_when(ETC==0~as.integer(1), TRUE~as.integer(0)),
                heterotroph_withETC = 
                  case_when((heterotroph==1&ETC==1)~as.integer(1), TRUE~as.integer(0))
  )
####
select_cols = c("id", "domain", "phylum", "habitat", "depth", "bp", "mingentime", "OGT")

ecosysguilds = trait_matrixatgranularity3 %>% 
  dplyr::left_join(rule_matrix, by = c("id" = "id")) %>% 
  dplyr::left_join(hmm_matrix, by = c("id" = "id")) %>% 
  dplyr::left_join(genomeset_growthpred, by = c("id" = "id")) %>%
  dplyr::left_join(genomeset_metadata, by = c("id" = "id"))  %>%
  dplyr::left_join(genomelength, by = c("id" = "id"))  %>%
  dplyr::select(c(select_cols,select_traits, select_rules, select_genes))
ecosysguilds = ecosysguilds %>%
  dplyr::mutate(ETC = 
                  case_when((get(selected_traitsrulesgenes[["ETC_traits"]][1])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][2])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][3])==1|
                             get(selected_traitsrulesgenes[["ETC_traits"]][4])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(heterotroph = 
                  case_when((get(selected_traitsrulesgenes[["heterotrophic_traits"]][1])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][2])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][3])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][4])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][5])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][6])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][7])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][8])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][9])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][10])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][11])==1|
                             get(selected_traitsrulesgenes[["heterotrophic_traits"]][12])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(fermentation = 
                  case_when((get(selected_traitsrulesgenes[["fermentation_traits"]][1])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][2])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][3])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][4])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][5])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][6])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][7])==1|
                             get(selected_traitsrulesgenes[["fermentation_traits"]][8])==1)~as.integer(1), TRUE~as.integer(0))) %>%
  dplyr::mutate(denitrification = 
                  case_when((get(selected_traitsrulesgenes[["denitrification_traits"]][1])==1|
                    get(selected_traitsrulesgenes[["denitrification_traits"]][2])==1|
                    get(selected_traitsrulesgenes[["denitrification_traits"]][3])==1|
                    get(selected_traitsrulesgenes[["denitrification_traits"]][4])==1)~as.integer(1), TRUE~as.integer(0)),
                ammonia_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["NH4_NO2_oxidation_traits"]][1])==1)~as.integer(1), TRUE~as.integer(0)),
                nitrite_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["NH4_NO2_oxidation_traits"]][2])==1)~as.integer(1), TRUE~as.integer(0)),
                nitrogenfixation = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1)~as.integer(1), TRUE~as.integer(0)),
                aerobic_diazotroph = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1&
                             ETC==1)~as.integer(1), TRUE~as.integer(0)),
                anaerobic_diazotroph = 
                  case_when((get(selected_traitsrulesgenes[["nitrogenfixation_traits"]][1])==1&
                             ETC==0)~as.integer(1), TRUE~as.integer(0)),
                methane_oxidation = 
                  case_when((get(selected_traitsrulesgenes[["methanemethanoloxidation_traits"]][1])==1&
                             ETC==1)~as.integer(1), TRUE~as.integer(0)),
                acetoclastic_methanogenesis = 
                  case_when((get(selected_traitsrulesgenes[["acetoclasticmethanogenesis_traits"]][1])==1&
                             (mcrA==1|mcrB==1|mcrG==1))~as.integer(1), TRUE~as.integer(0)),
                hydrogenotrophic_methanogenesis = 
                  case_when((get(selected_traitsrulesgenes[["hydrogenotrophicmethanogenesis_traits"]][1])==1&
                             (mcrA==1|mcrB==1|mcrG==1))~as.integer(1), TRUE~as.integer(0)),
                noETC = 
                  case_when(ETC==0~as.integer(1), TRUE~as.integer(0)),
                heterotroph_withETC = 
                  case_when((heterotroph==1&ETC==1)~as.integer(1), TRUE~as.integer(0))
                ) %>%
  dplyr::select(c(select_cols, `denitrification`, `ammonia_oxidation`, `nitrite_oxidation`, 
    `nitrogenfixation`, `aerobic_diazotroph`, `anaerobic_diazotroph`,
    `methane_oxidation`, `hydrogenotrophic_methanogenesis`, `acetoclastic_methanogenesis`,
    `heterotroph`, `heterotroph_withETC`, `ETC`, `noETC`, 
    select_rules, select_genes)) %>%
  dplyr::rename(`genome` = `id`)
write.table(ecosysguilds, file = file.path(base, "IsogenieGenomes.ecosysguilds.xls"), sep = "\t", 
            row.names = F, col.names = T, quote = F)

# some hmm level checks
# trait_check[["gene_check"]][["methanogenesis"]][["hydrogenotrophic"]]
# hmm_matrix_select = hmm_matrix %>% 
#   dplyr::mutate_if(is.factor, ~as.numeric(as.character(.x))) %>% 
#   dplyr::inner_join(genomeset_metadata, by = c("id" = "id")) %>% 
#   select(c(`id`, `domain`, `phylum`, trait_check[["gene_check"]][["methanogenesis"]][["hydrogenotrophic"]])) %>%
#   dplyr::mutate(sum = rowSums(across(where(is.numeric))))
# write.table(hmm_matrix_select, file = file.path(base, "IsogenieGenomes.hydrogenotrophic.xls"), sep = "\t", 
#             row.names = F, col.names = T, quote = F)





