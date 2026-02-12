library(dplyr)
library(ggplot2)
library(Metrics)
library(Hmisc)
library(xgboost)
library(microtrait)
library(checkmate)
library(mlr)
library(caret)
#library(xlsx)

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
source(file.path(base, "scripts/misc.R"))

binary_traits = traits_listbygranularity[[3]] %>%
  dplyr::filter(`microtrait_trait-type` == "binary") %>%
  dplyr::pull(`microtrait_trait-name`) %>%
  as.character()
count_traits = traits_listbygranularity[[3]] %>%
  dplyr::filter(`microtrait_trait-type` == "count") %>%
  dplyr::pull(`microtrait_trait-name`) %>%
  as.character()

#########################
# 1. read microtrait data-filter genomes not in the phylotree (9)
#########################
# MAG level trait data
mags_microtrait_hmm_matrix.file = file.path(base, "results/bins_microtrait/neon.hmm_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(base, "results/bins_microtrait/neon.trait_matrixatgranularity3.final.txt")
mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::select(-c("img-taxon-oid", "SampleSiteCode", "QC_and_Genome_Assembly.Filtered Data"))

# list of dereplicated genome ids: 1665
neon_derep_genomeids = read.table(file.path(base, "results/neon-dastool_bins.dRep_comp50cont25.ids.txt"),
                                  check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()

tree_file = file.path(base, "results/bins_phylogeny/rp15.concatenated.msa.fasttree")
tree = ape::read.tree(tree_file)
tree$tip.label = sub(".prodigal", "", tree$tip.label)

# restrict trait/coverage data to genomes to tree tips
# 9 not in the tree
neon_derep_genomeids_intree = intersect(neon_derep_genomeids %>% pull(id), tree$tip.label)

trait_matrixatgranularity3 = mags_microtrait_matrixatgranularity3 %>%
  dplyr::filter(`mag-id` %in% neon_derep_genomeids_intree)

ngenomes = nrow(trait_matrixatgranularity3)
# turn count traits into numeric, binary traits into logical
trait_matrixatgranularity3 = trait_matrixatgranularity3 %>%
  dplyr::mutate_at(count_traits, list(~as.numeric(.))) %>%
  dplyr::mutate_at(binary_traits, list(~as.logical(.))) %>%
  dplyr::mutate_at("mag-id", list(~as.character(.)))
#message(nrow(trait_matrixatgranularity3))
#idcol = "id"; col2ignore = c("mingentime", "ogt"); method = "wishart"; binarytype = "logical"; byrow = 1; verbose = TRUE

####
#2. calculate genome-to-genome distances based on trait profiles
####
# wishart distance: 382 guilds --> 70% of variance
# gower 232 guilds --> 70% of variance
genomeset_distances_wishart = trait_matrixatgranularity3 %>% 
  calc_mixeddist(idcol = "mag-id", col2ignore = c("length", "mgt", "ogt"), method = "wishart", binarytype = "logical", byrow = 1, verbose = TRUE)

genomeset_distances_gower = trait_matrixatgranularity3 %>% 
  calc_mixeddist(idcol = "mag-id", col2ignore = c("length", "mgt", "ogt"), method = "gower", binarytype = "logical", byrow = 1, verbose = TRUE)

genomeset_distances = genomeset_distances_gower
nguilds = 232
clusters_traitmatrix = hclust(genomeset_distances, method = "complete", members = NULL)
v = cutree(clusters_traitmatrix, 232)
genome2guild = data.frame(guild = factor(v))
rownames(genome2guild) = names(v)
adonis_results = vegan::adonis2(genomeset_distances ~ guild, data = genome2guild, perm = 1)




calc_mixeddist = function(trait_matrix, idcol = "mag-id", col2ignore = c("length", "mgt", "ogt"), method = "wishart", binarytype = "logical", byrow = 1, verbose = TRUE) {
  # Calculate distances for mixed variable data such as
  # Gower, Podani, Wishart, Huang, Harikumar-PV, and Ahmad-Dey
  #methods = c("gower", "wishart", "podani", "huang", "harikumar", "ahmad")
  #d_gower = distmix(trait_matrix %>% dplyr::select(-1) %>% as.data.frame(),
  #                    method = "gower", idnum = idnum, idbin = idbin)
  trait_matrix = trait_matrixatgranularity3
  if(verbose) {message("Calculating trait distance matrix for ", nrow(trait_matrix), " genomes.")}
  matrix = trait_matrix %>% dplyr::select(-idcol) %>% dplyr::select(-any_of(col2ignore)) %>% as.data.frame()
  rownames(matrix) = trait_matrix %>% dplyr::pull(1)
  idnum = trait_matrix %>% dplyr::select(-idcol) %>% dplyr::select(-any_of(col2ignore)) %>% as.data.frame() %>%
    select(which(sapply(.,is.double))) %>%
    colnames() %>% match(colnames(matrix))
  if(binarytype == "logical") {
    idbin = trait_matrix %>% dplyr::select(-idcol) %>% dplyr::select(-any_of(col2ignore)) %>% as.data.frame() %>%
      select(which(sapply(.,is.logical))) %>%
      colnames() %>% match(colnames(matrix))
    # distmix returns type matrix
    distance = kmed::distmix(matrix,
                             method = method, idnum = idnum, idbin = idbin)
  }
  if(binarytype == "factor") {
    idcat = trait_matrix %>% dplyr::select(-idcol) %>% dplyr::select(-any_of(col2ignore)) %>% as.data.frame() %>%
      select(which(sapply(.,is.factor))) %>%
      colnames() %>% match(colnames(matrix))
    distance = kmed::distmix(matrix,
                             method = method, idnum = idnum, idcat = idcat)
  }
  distance = as.dist(distance)
  distance
}


