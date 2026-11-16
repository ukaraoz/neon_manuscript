#########
### Biclustering of the genome x trait matrix (6,216 dereplicated East River MAGs,
### bins2traits_final_wcoverage.txt: microtrait + custom traits).
###
### Part 1 (this section): build a binary genome x trait matrix and flag uninformative traits
###   - binary traits (104 microtrait + 55 custom): used as is (0/1)
###   - count traits (77 microtrait): per Mb of estimated genome size (length / completeness),
###     then binarized as "above the median across genomes"; if the median is 0, as presence (> 0)
###   - uninformative traits:
###       constant        : same value in all genomes
###       duplicate       : identical binary column to an earlier trait (first occurrence kept)
###       near-universal  : prevalence >= max_prevalence
###       rare            : prevalence <  min_prevalence
### Part 2 (to be added): biclustering (Bimax, QUBIC check), significance, bicluster annotation.
#########
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(microtrait)
})

########################
# settings
########################
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
out_dir = file.path(base, "results/biclustering")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

max_prevalence = 0.95   # traits present in >= 95% of genomes are flagged near-universal
min_bicluster_genomes = 20   # minimum number of genomes in a bicluster (Part 2)
min_trait_genomes = min_bicluster_genomes   # traits present in fewer genomes are flagged rare
# ecologically key traits kept regardless of prevalence (unless constant or duplicate)
keep_always = c(
  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:aerobic methane oxidation pathway",
  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:soluble methane monooxygenase (sMMO)",  # formerly mislabelled "anaerobic methane oxidation pathway"
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from trimethylamine",
  "Resource Use:Chemotrophy:chemolithoautotrophy:arsenite oxidation")

genomeid_col = "genome"
taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")

########################
# 1. read traits and genome size
########################
wcov = read.table(file.path(data_dir, "bins2traits_final_wcoverage.txt"), header = TRUE, sep = "\t",
                  check.names = FALSE, quote = "", comment.char = "") %>% tibble::as_tibble()
fastq_cols = grep(" Relative Abundance \\(%\\)$", colnames(wcov), value = TRUE)
trait_cols = setdiff(colnames(wcov), c(genomeid_col, taxonomy_cols, fastq_cols))

genome_info = read.csv(file.path(data_dir, "drep_data_tables/genomeInfo.csv"), check.names = FALSE) %>%
  dplyr::mutate(genome = sub("\\.fa$", "", genome),
                estimated_size = length / (completeness / 100)) %>%
  dplyr::select(genome, completeness, length, estimated_size)
stopifnot(all(wcov[[genomeid_col]] %in% genome_info$genome))

t3 = traits_listbygranularity[[3]] %>% dplyr::mutate(across(everything(), as.character))
trait_info = tibble::tibble(trait = trait_cols, col = match(trait_cols, colnames(wcov))) %>%
  dplyr::left_join(t3 %>% dplyr::select(trait = `microtrait_trait-name`, mt_type = `microtrait_trait-type`), by = "trait") %>%
  dplyr::mutate(source = ifelse(is.na(mt_type), "custom", "microtrait"),
                type = ifelse(!is.na(mt_type) & mt_type == "count", "count", "binary"),
                strategy = stringr::str_extract(trait, "^[^:]+"),
                short_name = sub("^.*:", "", trait)) %>%
  dplyr::select(-mt_type)
count_traits = trait_info$trait[trait_info$type == "count"]
binary_traits = trait_info$trait[trait_info$type == "binary"]
stopifnot(all(sapply(wcov[binary_traits], function(v) all(v %in% c(0, 1)))))

########################
# 2. binary genome x trait matrix
########################
size_mb = genome_info$estimated_size[match(wcov[[genomeid_col]], genome_info$genome)] / 1e6
counts_per_mb = sapply(wcov[count_traits], function(v) as.numeric(v) / size_mb)
count_median = apply(counts_per_mb, 2, median)
count_binary = sapply(count_traits, function(t) {
  if(count_median[t] > 0) as.integer(counts_per_mb[, t] > count_median[t]) else as.integer(counts_per_mb[, t] > 0)
})
B = cbind(as.matrix(wcov[binary_traits]), count_binary)[, trait_cols]
rownames(B) = wcov[[genomeid_col]]
storage.mode(B) = "integer"

trait_info = trait_info %>%
  dplyr::mutate(binarization = dplyr::case_when(type == "binary" ~ "as is",
                                                count_median[trait] > 0 ~ sprintf("per Mb > median (%.3g)", count_median[trait]),
                                                TRUE ~ "per Mb > 0 (median = 0)"),
                prevalence_raw = colMeans(as.matrix(wcov[trait_cols]) > 0),
                prevalence = colMeans(B))

########################
# 3. flag uninformative traits
########################
is_constant = apply(B, 2, function(v) length(unique(v)) < 2)
dup_of = rep(NA_character_, ncol(B)); names(dup_of) = colnames(B)
key = apply(B, 2, function(v) paste(which(v == 1L), collapse = ","))
first_with_key = colnames(B)[match(key, key)]
dup_of[!is_constant & first_with_key != colnames(B)] = first_with_key[!is_constant & first_with_key != colnames(B)]

stopifnot(all(keep_always %in% trait_cols))
trait_info = trait_info %>%
  dplyr::mutate(n_genomes = colSums(B)[trait],
                duplicate_of = unname(dup_of[trait]),
                flag = dplyr::case_when(is_constant[trait] ~ "constant",
                                        !is.na(duplicate_of) ~ "duplicate",
                                        trait %in% keep_always ~ "keep (key trait)",
                                        prevalence >= max_prevalence ~ "near-universal",
                                        n_genomes < min_trait_genomes ~ "rare",
                                        TRUE ~ "keep"),
                use = flag %in% c("keep", "keep (key trait)"))
write.table(trait_info, file.path(out_dir, "trait_filter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(list(B = B, trait_info = trait_info, max_prevalence = max_prevalence,
             min_trait_genomes = min_trait_genomes, keep_always = keep_always),
        file.path(out_dir, "binary_trait_matrix.rds"))

message(nrow(B), " genomes x ", ncol(B), " traits")
print(table(trait_info$flag))
