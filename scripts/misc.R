read_gtdbtaxonomy <- function(file) {
  #file = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript/data/gtdbtk.ar53bac120.summary.tsv"
  taxonomy = readr::read_tsv(file) %>%
    dplyr::select(user_genome, classification) %>%
    tidyr::separate(classification, 
                    into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
                    sep = ";",
                    remove = F) %>%
    dplyr::mutate(across(.cols = c("domain", "phylum", "class", "order", "family", "genus", "species"),
                           .fns = ~str_replace(., "d__|p__|c__|o__|f__|g__|s__", ""))) %>%
    dplyr::mutate(class = paste0(phylum, "__", class),
                  order = paste0(class, "__", order),
                  family = paste0(order, "__", family),
                  genus = paste0(family, "__", genus))
  
  taxonomy_reformat = readr::read_tsv(file) %>%
    dplyr::select(user_genome, classification) %>%
    tidyr::separate(classification, 
                    into = c("domain", "phylum", "class", "order", "family", "genus", "species"), 
                    sep = ";",
                    remove = F) %>%
    dplyr::mutate(phylum = paste0(domain, "-", phylum),
                  class = paste0(phylum, "-", class),
                  order = paste0(class, "-", order),
                  family = paste0(order, "-", family),
                  genus = paste0(family, "-", genus))
  
  allphyla = data.frame(table(taxonomy %>% pull(phylum)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "phylum")
  allclass = data.frame(table(taxonomy %>% pull(class)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "class")
  allorder = data.frame(table(taxonomy %>% pull(order)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "order")
  allfamily = data.frame(table(taxonomy %>% pull(family)), stringsAsFactors = F) %>% 
    tibble::as_tibble() %>% 
    dplyr::rename(taxa = Var1, count = Freq) %>%
    dplyr::mutate(taxa = as.character(taxa)) %>%
    dplyr::mutate(level = "family")
  alltaxa = rbind(allphyla, allclass, allorder, allfamily)
  result = list(taxonomy_reformat = taxonomy_reformat, 
                taxonomy = taxonomy,
                alltaxa = alltaxa)
  result
  #alltaxa = read_gtdbtaxonomy("/Users/ukaraoz/Work/nick/data/mag2gtdbtk.summary.tsv")$alltaxa
  #write.table(alltaxa, 
  #             file = file.path(base, "results/alltaxa.xls"), 
  #             row.names = F, col.names = F, sep = "\t", quote = F)
  #
}

get_taxonomy_cols <- function() {
  taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
  return(taxonomy_cols)
}

read_coverm_genome <- function(coverm_outfile) {
  #coverm_outfile = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript/data/ER_allgenomes_allsample_coverm.txt"
  mapping = read.table(coverm_outfile, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::filter(Genome != "unmapped")
  mapping_unmapped = read.table(coverm_outfile, check.names = F, header = T, sep = "\t") %>% tibble::as_tibble() %>%
    dplyr::select(Genome, ends_with(" Relative Abundance (%)")) %>% 
    dplyr::filter(Genome == "unmapped") %>% 
    dplyr::rename_with(stringr::str_replace, 
                       pattern = ".anqdpht.fastq.gz Relative Abundance \\(%\\)|.filter-METAGENOME.fastq.gz Relative Abundance \\(%\\)",
                       replacement = "") %>%
    dplyr::select(-Genome)
  percentreads_mapped_temp = 100 - mapping_unmapped
  percentreads_mapped = data.frame(fastq = colnames(percentreads_mapped_temp), 
                                   percentreads_mapped = as.numeric(percentreads_mapped_temp[1,]))
  #colnames(mapping) = gsub("scaffoldswrploci.fa-vs-", "", colnames(mapping))

  relabundance = mapping %>% select(Genome, ends_with(" Relative Abundance (%)")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Relative Abundance \\(%\\)|.filter-METAGENOME.fastq.gz Relative Abundance \\(%\\)",
                replacement = "") %>%
    column_to_rownames(var = "Genome")

  relabundance_withinmapped = relabundance %>%
    mutate(across(.cols = everything(), ~ ./sum(.)*100))

  readcounts = mapping %>% select(Genome, ends_with(" Read Count")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Read Count|.filter-METAGENOME.fastq.gz Read Count",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  readsperbase = mapping %>% select(Genome, ends_with(" Reads per base")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Reads per base|.filter-METAGENOME.fastq.gz Reads per base",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  meancoverage = mapping %>% select(Genome, ends_with(" Trimmed Mean")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz Trimmed Mean|.filter-METAGENOME.fastq.gz Trimmed Mean",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  rpkm = mapping %>% select(Genome, ends_with(" RPKM")) %>% 
    rename_with(stringr::str_replace, 
                pattern = ".anqdpht.fastq.gz RPKM|.filter-METAGENOME.fastq.gz RPKM",
                replacement = "") %>%
    column_to_rownames(var = "Genome")
  coverm_results = list()
  coverm_results[["relabundance"]] = relabundance
  coverm_results[["relabundance_unmapped"]] = mapping_unmapped
  coverm_results[["relabundance_withinmapped"]] = relabundance_withinmapped
  coverm_results[["readcounts"]] = readcounts
  coverm_results[["readsperbase"]] = readsperbase
  coverm_results[["meancoverage"]] = meancoverage
  coverm_results[["rpkm"]] = rpkm
  coverm_results[["percentreads_mapped"]] = percentreads_mapped
  return(coverm_results)
}