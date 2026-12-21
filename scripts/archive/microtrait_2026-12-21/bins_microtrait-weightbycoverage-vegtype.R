library(dplyr)
library(tibble)
library(stringr)
library(microtrait)
base = "/Users/ukaraoz/Work/EastRiver/synthesis/vegtype-preston"

read_coverm <- function(mapping.file) {
  # dplyr, tibble
  #mapping.file = "/Users/ukaraoz/Work/EastRiver/synthesis/vegtype-preston/180923_coverm_output.txt"
  
  mapping = read.table(mapping.file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::filter(Genome != "unmapped")
  mapping_unmapped = read.table(mapping.file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    select(Genome, ends_with("Relative Abundance (%)")) %>% 
    dplyr::filter(Genome == "unmapped")
   
  #colnames(mapping) = gsub("scaffoldswrploci.fa-vs-", "", colnames(mapping))

  relabundance = mapping %>% select(Genome, ends_with("Relative Abundance (%)")) %>% 
    rename_with(stringr::str_replace, pattern = "Relative Abundance \\(%\\)", replacement = "") %>%
    rename_with(stringr::str_replace, pattern = "_.*", replacement = "")
    
  relabundance_unmapped = read.table(mapping.file, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    select(Genome, ends_with("Relative Abundance (%)")) %>% 
    rename_with(stringr::str_replace, pattern = "Relative Abundance \\(%\\)", replacement = "") %>%
    dplyr::filter(Genome == "unmapped") %>% 
    column_to_rownames(var = "Genome")

  readcounts = mapping %>% select(Genome, ends_with("Read Count")) %>% 
    rename_with(stringr::str_replace, pattern = "Read Count", replacement = "") %>%
    rename_with(stringr::str_replace, pattern = "_.*", replacement = "")
  readsperbase = mapping %>% select(Genome, ends_with("Reads per base")) %>% 
    rename_with(stringr::str_replace, pattern = "Reads per base", replacement = "") %>%
    rename_with(stringr::str_replace, pattern = "_.*", replacement = "")
  rpkm = mapping %>% select(Genome, ends_with("RPKM")) %>% 
    rename_with(stringr::str_replace, pattern = "RPKM", replacement = "") %>%
    rename_with(stringr::str_replace, pattern = "_.*", replacement = "")
  meancoverage = mapping %>% select(Genome, ends_with(" Trimmed Mean")) %>% 
    rename_with(stringr::str_replace, pattern = " Trimmed Mean", replacement = "") %>%
    rename_with(stringr::str_replace, pattern = "_.*", replacement = "")
  coverm_results = list()
  coverm_results[["relabundance"]] = relabundance
  #coverm_results[["relabundance_unmapped"]] = relabundance_unmapped
  coverm_results[["readcounts"]] = readcounts
  coverm_results[["readsperbase"]] = readsperbase
  coverm_results[["rpkm"]] = rpkm
  coverm_results[["meancoverage"]] = meancoverage
  return(coverm_results)
}
########################
# read microtrait output
mags_microtrait_hmm_matrix.file = file.path(base, "vegtype.hmm_matrix.txt")
mags_microtrait_rule_matrix.file = file.path(base, "vegtype.rule_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(base, "vegtype.trait_matrixatgranularity3.txt")
# read MAG trait data
mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_rule_matrix = read.table(mags_microtrait_rule_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
########################
coverm_results = read_coverm(file.path(base, "180923_coverm_output.txt"))
nbp = read.table(file.path(base, "sample2bp.txt"), sep = "\t", header = T, check.names = F) %>% tibble::as_tibble()

#readcounts = coverm_results[["readcounts"]]
#relabundance = coverm_results[["relabundance"]]
#readsperbase = coverm_results[["readsperbase"]]
#rpkm = coverm_results[["rpkm"]]

meancoverage = coverm_results[["meancoverage"]]
meancoverage_norm = meancoverage %>% as.data.frame()
for(c in 2:ncol(meancoverage_norm)) {meancoverage_norm[, c] = NA}
for(c in 2:ncol(meancoverage_norm)) {
  nbp.this = nbp %>% dplyr::filter(sample == colnames(meancoverage_norm)[c]) %>% dplyr::pull(`fastq-total`)
  scaling_factor = 1E12
  temp = (meancoverage %>% dplyr::pull(colnames(meancoverage_norm)[c])/nbp.this) * scaling_factor
  meancoverage_norm[, colnames(meancoverage_norm)[c]] = temp
}
meancoverage_norm = meancoverage_norm %>% 
  dplyr::mutate(Genome = stringr::str_replace(Genome, ".contigs", ""))
meancoverage_norm = meancoverage_norm %>% tibble::as_tibble()
########################

########################
# weigth MAG traits by mean coverage
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()

all_genomes = meancoverage_norm %>% dplyr::pull(Genome)
all_samples = colnames(meancoverage_norm)[-1]
all_traits = c(count_traits, binary_traits)

# traits
#all_genomes = rownames(relabundance)
samples_by_traits = matrix(nrow = length(all_samples), ncol = length(all_traits))
rownames(samples_by_traits) = all_samples
colnames(samples_by_traits) = all_traits
for(i in 1:length(all_samples)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3, by = c("Genome" = "id"))
  for(j in 1:length(all_traits)) {
    samples_by_traits[all_samples[i], all_traits[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_traits[j]))
  }
}
samples_by_traits = data.frame(sample = rownames(samples_by_traits), samples_by_traits, check.names = F) %>% tibble::as_tibble()

# rules
#all_genomes = rownames(relabundance)
all_rules = mags_microtrait_rule_matrix %>% select(-c("id")) %>% colnames()
samples_by_rules = matrix(nrow = length(all_samples), ncol = length(all_rules))
rownames(samples_by_rules) = all_samples
colnames(samples_by_rules) = all_rules
for(i in 1:length(all_samples)) {
  #cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_rule_matrix, by = c("Genome" = "id"))
  for(j in 1:length(all_rules)) {
    samples_by_rules[all_samples[i], all_rules[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_rules[j]))
  }
}
samples_by_rules = data.frame(sample = rownames(samples_by_rules), samples_by_rules, check.names = F) %>% tibble::as_tibble()

# hmms
#all_genomes = rownames(relabundance)
all_hmms = mags_microtrait_hmm_matrix %>% select(-c("id")) %>% colnames()
samples_by_hmms = matrix(nrow = length(all_samples), ncol = length(all_hmms))
rownames(samples_by_hmms) = all_samples
colnames(samples_by_hmms) = all_hmms
for(i in 1:length(all_samples)) {
  cat(i, "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(Genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_hmm_matrix, by = c("Genome" = "id"))
  for(j in 1:length(all_hmms)) {
    samples_by_hmms[all_samples[i], all_hmms[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_hmms[j]))
  }
}
samples_by_hmms = data.frame(fastq = rownames(samples_by_hmms), samples_by_hmms, check.names = F) %>% tibble::as_tibble()

write.table(samples_by_rules %>% as.data.frame, 
            file = file.path(base, "vegtype_weighted_samples2rules.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

write.table(samples_by_hmms %>% as.data.frame, 
            file = file.path(base, "vegtype_weighted_samples2hmms.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)

write.table(samples_by_traits %>% as.data.frame, 
            file = file.path(base, "vegtype_weighted_samples2traits.txt"), 
            row.names = F, col.names = T, sep = "\t", quote = F)
###############
