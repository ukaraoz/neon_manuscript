library(dplyr)
library(tibble)
library(stringr)
library(microtrait)
base = "/Users/ukaraoz/Work/EastRiver/synthesis"
source(file.path(base, "scripts/misc.R"))

########################
# read biogeo and remotesensing data
biogeoremote_temp = read_biogeoremote(data_file = file.path(base, "data/biogeo_remote/NEON_master.bgc_RS_11.18.2022.csv"),
                                      variables_file = file.path(base, "data/biogeo_remote/biogeo-remote-variables.txt"))
biogeoremote = biogeoremote_temp$data
########################

########################
# this is to read sample2imgmetadata
sample2imgmetadata = read.table(file.path(base, "results/neon-img_metadata.txt"), header = T, check.names = F, as.is = T, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::mutate(SampleSiteCode = stringr::str_replace(sample, "-SC-SDNA", "")) %>%
  dplyr::mutate(`taxon-oid` = as.character(`taxon-oid`)) %>%
  dplyr::select(SampleSiteCode, `taxon-oid`, `QC_and_Genome_Assembly.Filtered Data`)
########################


########################
# read microtrait output and update for amopmobytaxonomy
mags_microtrait_hmm_matrix.file = file.path(base, "results/bins_microtrait/neon.hmm_matrix.txt")
mags_microtrait_rule_matrix.file = file.path(base, "results/bins_microtrait/neon.rule_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(base, "results/bins_microtrait/neon.trait_matrixatgranularity3.txt")
mags_microtrait_matrixatgranularity3.pmoamobytaxonomy.file = file.path(base, "results/bins_microtrait/neon.trait_matrixatgranularity3.pmoamobytaxonomy.txt")
# read MAG trait data
mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_rule_matrix = read.table(mags_microtrait_rule_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3_pmoamobytaxonomy = read.table(mags_microtrait_matrixatgranularity3.pmoamobytaxonomy.file, header = T, check.names =F, sep = "\t") %>% as_tibble()

traits = c("Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
"Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation")
mags_microtrait_matrixatgranularity3 = mags_microtrait_matrixatgranularity3 %>%
  dplyr::select(-traits) %>%
  dplyr::left_join(mags_microtrait_matrixatgranularity3_pmoamobytaxonomy, by = c("id" = "genome")) %>%
  dplyr::rename(`mag-id` = id) %>%
  dplyr::mutate(`img-taxon-oid` = stringr::str_replace_all(`mag-id`,c("metabat.|cocacola." = "", "\\..*" = ""))) %>%
  dplyr::left_join(sample2imgmetadata, by = c("img-taxon-oid" = "taxon-oid")) %>%
  dplyr::select(`mag-id`, `img-taxon-oid`, `SampleSiteCode`, everything())
#write.table(mags_microtrait_matrixatgranularity3 %>% as.data.frame, 
#            file = file.path(base, "results/bins_microtrait/neon.trait_matrixatgranularity3.final.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)

########################
# MAG coverage
#   read coverm outputs
#   done once
if(!file.exists(file.path(base, "results", "bins_covermout.txt"))) {
  coverm.outfiles = dir(file.path(base, "results/bins_covermout"), pattern = ".txt$")
  temp = read.table(file.path(base, "results/bins_covermout", coverm.outfiles[1]), check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() 
  colnames = colnames(temp)
  for(i in 2:length(coverm.outfiles)) {
    current = read.table(file.path(base, "results/bins_covermout", coverm.outfiles[i]), check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() 
    colnames = c(colnames, colnames(current))
    temp = temp %>% 
      dplyr::left_join(current, by = c("Genome" = "Genome"))
    #samples = grep(" RPKM", colnames(temp), value = T)
    #allsamples = c(allsamples, samples)
  }
  write.table(temp, file = file.path(base, "results", "bins_covermout.txt"), sep = "\t", row.names = F, col.names = T, quote = F)
} else {
  coverm_results = read_coverm(file.path(base, "results", "bins_covermout.txt"))
}

#readcounts = coverm_results[["readcounts"]]
#relabundance = coverm_results[["relabundance"]]
#readsperbase = coverm_results[["readsperbase"]]
#rpkm = coverm_results[["rpkm"]]
nreads = read.table(file.path(base, "results/fastqid2readcounts.txt"), sep = "\t", header = T, check.names = F) %>% tibble::as_tibble()
meancoverage = coverm_results[["meancoverage"]]
colnames(meancoverage) = sub(".filter-METAGENOME", "", colnames(meancoverage))
meancoverage_norm = meancoverage %>% as.data.frame()
for(c in 2:ncol(meancoverage_norm)) {meancoverage_norm[, c] = NA}
for(c in 2:ncol(meancoverage_norm)) {
  nreads.this = nreads %>% dplyr::filter(fastq == colnames(meancoverage_norm)[c]) %>% dplyr::pull(gbp)
  scaling_factor = 1E3
  temp = (meancoverage %>% dplyr::pull(colnames(meancoverage_norm)[c])/nreads.this) * scaling_factor
  meancoverage_norm[, colnames(meancoverage_norm)[c]] = temp
}
meancoverage_norm = meancoverage_norm %>% tibble::as_tibble()
# to write is after removing fastq's that are redundant for some samples
# "52585.2.389012.GCAAGATC-GCAAGATC" "52616.1.394886.GCCTATCA-GCCTATCA"
#intersect(sample2imgmetadata %>% pull(`QC_and_Genome_Assembly.Filtered Data`), colnames(meancoverage_norm))
meancoverage_norm_towrite = meancoverage_norm %>%
  dplyr::select(-setdiff(colnames(meancoverage_norm),c("Genome", sample2imgmetadata %>% pull(`QC_and_Genome_Assembly.Filtered Data`)))) %>%
  dplyr::rename(`mag-id` = Genome)

colnames(meancoverage_norm_towrite)[-1] = colnames(meancoverage_norm_towrite)[-1] %>% tibble::as_tibble() %>% 
  dplyr::right_join(sample2imgmetadata, by = c("value" = "QC_and_Genome_Assembly.Filtered Data")) %>%
  pull(SampleSiteCode)
# after colname change, the order should be the same as the original
#write.table(meancoverage_norm_towrite, 
#            file = file.path(base, "results/neon-bins_meancoverage_depthnormalized.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)
########################


########################
# weigth MAG traits by mean coverage
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()

all_genomes = meancoverage_norm %>% dplyr::pull(Genome)
all_fastqs = colnames(meancoverage_norm)[-1]
all_traits = c(count_traits, binary_traits)

# 1. traits
#all_genomes = rownames(relabundance)
fastqs_by_traits = matrix(nrow = length(all_fastqs), ncol = length(all_traits))
rownames(fastqs_by_traits) = all_fastqs
colnames(fastqs_by_traits) = all_traits
for(i in 1:length(all_fastqs)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_fastqs[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3, by = c("Genome" = "mag-id"))
  for(j in 1:length(all_traits)) {
    fastqs_by_traits[all_fastqs[i], all_traits[j]] = 
      (temp1 %>% dplyr::pull(all_fastqs[i])) %*% (temp1 %>% dplyr::pull(all_traits[j]))
  }
}
fastqs_by_traits = data.frame(fastq = rownames(fastqs_by_traits), fastqs_by_traits, check.names = F) %>% tibble::as_tibble()

# 2. rules
#all_genomes = rownames(relabundance)
all_rules = mags_microtrait_rule_matrix %>% select(-c("id", "length", "mgt", "ogt")) %>% colnames()
fastqs_by_rules = matrix(nrow = length(all_fastqs), ncol = length(all_rules))
rownames(fastqs_by_rules) = all_fastqs
colnames(fastqs_by_rules) = all_rules
for(i in 1:length(all_fastqs)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_fastqs[i]) %>%
      dplyr::left_join(mags_microtrait_rule_matrix, by = c("Genome" = "id"))
  for(j in 1:length(all_rules)) {
    fastqs_by_rules[all_fastqs[i], all_rules[j]] = 
      (temp1 %>% dplyr::pull(all_fastqs[i])) %*% (temp1 %>% dplyr::pull(all_rules[j]))
  }
}
fastqs_by_rules = data.frame(fastq = rownames(fastqs_by_rules), fastqs_by_rules, check.names = F) %>% tibble::as_tibble()

# 3. hmms
#all_genomes = rownames(relabundance)
all_hmms = mags_microtrait_hmm_matrix %>% select(-c("id", "length", "mgt", "ogt")) %>% colnames()
fastqs_by_hmms = matrix(nrow = length(all_fastqs), ncol = length(all_hmms))
rownames(fastqs_by_hmms) = all_fastqs
colnames(fastqs_by_hmms) = all_hmms
for(i in 1:length(all_fastqs)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_fastqs[i]) %>%
      dplyr::left_join(mags_microtrait_hmm_matrix, by = c("Genome" = "id"))
  for(j in 1:length(all_hmms)) {
    fastqs_by_hmms[all_fastqs[i], all_hmms[j]] = 
      (temp1 %>% dplyr::pull(all_fastqs[i])) %*% (temp1 %>% dplyr::pull(all_hmms[j]))
  }
}
fastqs_by_hmms = data.frame(fastq = rownames(fastqs_by_hmms), fastqs_by_hmms, check.names = F) %>% tibble::as_tibble()


########################
# 4. UPDATE: create new traits to match N-cycle analysis
# i.e. for partial/complete denitrification, DNRA, aerobic ammonia oxidation
########################
N_traits = c("denitrification_toNO", "denitrification_toN2O", "denitrification_toN2",
             "DNRA", "aerobic ammonia oxidation_Bacteria", "aerobic ammonia oxidation_Archaea") 
neon_MAGleveltraitdata = read.table(file.path(base, "results/neon-MAGleveldata-select.txt"),
                                    check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()
# shorten the taxonomic lineage
neon_MAGleveltraitdata = neon_MAGleveltraitdata %>%
  dplyr::mutate(denitrification_toNO = case_when( (((nirS == 1) | (nirK == 1)) & (norB == 0) & (nosZ == 0)) ~ 1,
                                         TRUE ~ 0)) %>%
  dplyr::mutate(denitrification_toN2O = case_when( (((nirS == 1) | (nirK == 1)) & (norB == 1) & (nosZ == 0)) ~ 1,
                                         TRUE ~ 0)) %>%
  dplyr::mutate(denitrification_toN2 = case_when( (((nirS == 1) | (nirK == 1)) & (norB == 1) & (nosZ == 1)) ~ 1,
                                         TRUE ~ 0)) %>%
  dplyr::mutate(DNRA = case_when( ( (nirB == 1) | (nrfA == 1) ) ~ 1,
                                         TRUE ~ 0)) %>%
  dplyr::mutate(`aerobic ammonia oxidation_Bacteria` = 
    case_when( (`Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation` == 1) &
               (str_detect(classification, "^d__Bacteria") == 1)~ 1,
              TRUE ~ 0)) %>%
  dplyr::mutate(`aerobic ammonia oxidation_Archaea` = 
    case_when( (`Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation` == 1) &
               (str_detect(classification, "^d__Archaea") == 1)~ 1,
              TRUE ~ 0)) %>%
  dplyr::select(id, N_traits)

fastqs_by_Ntraits = matrix(nrow = length(all_fastqs), ncol = length(N_traits))
rownames(fastqs_by_Ntraits) = all_fastqs
colnames(fastqs_by_Ntraits) = N_traits
for(i in 1:length(all_fastqs)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_fastqs[i]) %>%
      dplyr::left_join(neon_MAGleveltraitdata, by = c("Genome" = "id"))
  for(j in 1:length(N_traits)) {
    fastqs_by_Ntraits[all_fastqs[i], N_traits[j]] = 
      (temp1 %>% dplyr::pull(all_fastqs[i])) %*% (temp1 %>% dplyr::pull(N_traits[j]))
  }
}
fastqs_by_Ntraits = data.frame(fastq = rownames(fastqs_by_Ntraits), fastqs_by_Ntraits, check.names = F) %>% tibble::as_tibble()

# for a few samples (12 and 261), there are 2 fastqs. For abundance weighting use one of those already picked in sample2imgmetadata
# don't merge with biogeo
fastqs_by_traits_towrite = fastqs_by_traits %>%
  dplyr::right_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
  dplyr::select(-fastq, -`taxon-oid`) %>%
  dplyr::select(SampleSiteCode, everything())
write.table(fastqs_by_traits_towrite %>% as.data.frame, 
            file = file.path(base, "results/neon-bins_sample2weighted_traits.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

fastqs_by_rules_towrite = fastqs_by_rules %>%
  dplyr::right_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
  dplyr::select(-fastq, -`taxon-oid`) %>%
  dplyr::select(SampleSiteCode, everything())
write.table(fastqs_by_rules_towrite %>% as.data.frame, 
            file = file.path(base, "results/neon-bins_sample2weighted_rules.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

fastqs_by_hmms_towrite = fastqs_by_hmms %>%
  dplyr::right_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
  dplyr::select(-fastq, -`taxon-oid`) %>%
  dplyr::select(SampleSiteCode, everything())
write.table(fastqs_by_hmms_towrite %>% as.data.frame, 
            file = file.path(base, "results/neon-bins_sample2weighted_hmms.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

fastqs_by_Ntraits_towrite = fastqs_by_Ntraits %>%
  dplyr::right_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
  dplyr::select(-fastq, -`taxon-oid`) %>%
  dplyr::select(SampleSiteCode, everything())
write.table(fastqs_by_Ntraits_towrite %>% as.data.frame, 
            file = file.path(base, "results/neon-bins_sample2weighted_Ntraits.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

# merge with biogeo
#fastqs_by_traits_wbiogeoremote = fastqs_by_traits %>%
#  dplyr::left_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
#  dplyr::select(-fastq) %>%
#  dplyr::select(sample, everything()) %>%
#  dplyr::left_join(biogeoremote, by = c("sample" = "SampleSiteCode"))
#write.table(fastqs_by_traits_wbiogeoremote %>% as.data.frame, 
#            file = file.path(base, "results/neon-bins_weighted_traits_wbiogeoremote.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)

#fastqs_by_rules_wbiogeoremote = fastqs_by_rules %>%
#  dplyr::left_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
#  dplyr::select(-fastq) %>%
#  dplyr::select(sample, everything()) %>%
#  dplyr::left_join(biogeoremote, by = c("sample" = "SampleSiteCode"))
#write.table(fastqs_by_rules_wbiogeoremote %>% as.data.frame, 
#            file = file.path(base, "results/neon-bins_weighted_rules_wbiogeoremote.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)
#
#fastqs_by_hmms_wbiogeoremote = fastqs_by_hmms %>%
#  dplyr::left_join(sample2imgmetadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
#  dplyr::select(-fastq) %>%
#  dplyr::select(sample, everything()) %>%
#  dplyr::left_join(biogeoremote, by = c("sample" = "SampleSiteCode"))
#write.table(fastqs_by_hmms_wbiogeoremote %>% as.data.frame, 
#            file = file.path(base, "results/neon-bins_weighted_hmms_wbiogeoremote.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)
#
#fastqs_by_traits_rules_hmms = fastqs_by_traits %>%
#  dplyr::left_join(fastqs_by_rules, by = c("fastq" = "fastq"), suffix = c("", ".y")) %>%
#  dplyr::left_join(fastqs_by_hmms, by = c("fastq" = "fastq"), suffix = c("", ".y"))
#
#neon_weighted_traits_rules_hmms = fastqs_by_traits_rules_hmms %>% 
#  dplyr::left_join(neon_metadata, by = c("fastq" = "QC_and_Genome_Assembly.Filtered Data")) %>%
#  dplyr::select(-fastq) %>%
#  dplyr::select(sample, `taxon-oid_ggkbase`, everything()) %>%
#  dplyr::select(!ends_with(".y"))
#write.table(neon_weighted_traits_rules_hmms %>% as.data.frame, 
#            file = file.path(base, "results/neon_weighted_traits_rules_hmms.txt"), 
#            row.names = F, col.names = T, sep = "\t", quote = F)


###############
