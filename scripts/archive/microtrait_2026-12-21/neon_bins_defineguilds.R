library(easypackages)
packages <- c("dplyr", "ggplot2", "Metrics", "Hmisc", "xgboost", "microtrait", "checkmate", "mlr", "caret", "readxl")
libraries(packages)

base = "/Users/ukaraoz/Work/EastRiver/synthesis"
outdir = file.path(base, "scripts/neon_manuscript/results")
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

# list of dereplicated genome ids: 907 medium/high quality genomes
neon_derep_genomeids = read.table(file.path(base, "results/neon-dastool_bins.dRep_comp50cont10.ids.txt"),
                                  check.names = F, header = T, sep = "\t") %>% tibble::as_tibble()

tree_file = file.path(base, "results/bins_phylogeny/rp15.concatenated.msa.fasttree")
tree = ape::read.tree(tree_file)
tree$tip.label = sub(".prodigal", "", tree$tip.label)

# restrict trait/coverage data to genomes to tree tips
# 8 not in the tree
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
#### 
# First, normalize count traits by genome length
####
trait_matrixatgranularity3_norm = trait_matrixatgranularity3 %>%
  dplyr::mutate_at(count_traits,
                   list(~./as.numeric(length) * 1E6)) %>%
  # code binary traits as logical
  dplyr::mutate_at(binary_traits, as.logical)

####
# Calculate distance matrix
####
distance_matrix = trait_matrixatgranularity3_norm %>% 
  calc_mixeddist(idcol = "mag-id", col2ignore = c("length", "mgt", "ogt"), method = "wishart", binarytype = "logical", byrow = 1, verbose = TRUE)
#genomeset_distances_gower = trait_matrixatgranularity3_norm %>% 
#  calc_mixeddist(idcol = "mag-id", col2ignore = c("length", "mgt", "ogt"), method = "gower", binarytype = "logical", byrow = 1, verbose = TRUE)

####
# Measure variance as a function of number of guilds
####
hclust_genomes = hclust(distance_matrix, method = "ward.D")
nguilds = seq(40, attr(distance_matrix, "Size")-1, 1)
adonis_results_temp =
  parallel::mclapply(2:length(nguilds),
                     function(i) {
                       v = cutree(hclust_genomes, nguilds[i])
                       genome2cluster = data.frame(guild = factor(v))
                       rownames(genome2cluster) = names(v)
                       adonis_results = vegan::adonis2(distance_matrix ~ guild, data = genome2cluster, perm = 1)
                       result = data.frame(`number of guilds` = nguilds[i], 
                                           `percent variance` = adonis_results["Model", "R2"]*100,
                                           check.names = F)
                     },
                     mc.cores = 4)
adonis_results = do.call("rbind", adonis_results_temp)
p = ggplot(adonis_results, aes(x=`number of guilds`, y=`percent variance`)) +
  geom_line() + geom_point(size=0.8) +
  #xlim(1, 500) +
  geom_hline(yintercept = 60, color = "red", size = 0.3) +
  geom_hline(yintercept = 70, color = "red", size = 0.3) +
  geom_hline(yintercept = 90, color = "red", size = 0.3) +
  scale_x_continuous(breaks = c(seq(0, attr(distance_matrix, "Size")-1, by = 20), attr(distance_matrix, "Size"))) +
  scale_y_continuous(breaks = seq(0, 100, by = 10)) +
  ggtitle("Trait variance across genomes") +
  xlab("number of guilds") +
  ylab("% explained variance") +
  theme(text = element_text(size = 22),
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 12, angle = 90))
# 182 guilds >70%; 299 guilds >80%
pdf_outfile = file.path(outdir, "traitvariance_acrossgenomes.pdf")
ggsave(p, height = 10, width = 16,
       filename = pdf_outfile)

####
# define guilds
####
nguilds = 182
hcut = cutree(hclust_genomes, nguilds)
genome2guild = data.frame(genome = names(hcut), guild = paste0("guild_", hcut)) %>% as_tibble()

temp = table(genome2guild[, "guild"])
guild2size = data.frame(guild = names(temp), `numberofgenomes` = as.numeric(temp)) %>% as_tibble()
genome2guild = genome2guild %>%
  dplyr::left_join(guild2size, by = c("guild" = "guild"))

####
# sample -> coverage weighted guilds
####
coverm_results = read_coverm(file.path(base, "results", "bins_covermout.txt"), neon_derep_genomeids_intree)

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
relabundance = meancoverage_norm %>%
  mutate(across(!Genome, ~ ./sum(.)*100))

temp = genome2guild %>%
  dplyr::left_join(relabundance, by = c("genome" = "Genome")) %>%
  dplyr::select(-c(genome, numberofgenomes)) %>%
  group_by(guild) %>%
  summarise(across(, sum))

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


