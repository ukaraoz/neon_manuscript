#########
### prepares several inputs for analysis from primary outputs 
#########
library(dplyr)
library(tibble)
library(stringr)
library(seqinr)
library(pheatmap)
library(ComplexHeatmap)
library(ggplot2)
library(microtrait)

base = "/Users/ukaraoz/Work/soil-column-warming/mg"
results_dir = file.path(base, "results")
out_dir = file.path(base, "results")
source(file.path(base, "scripts/misc.R"))

metadata_file = file.path(base, "sample2metadata.txt")
fastq2bp_file = file.path(base, "fastq2bp.txt")
coverm_outfile = file.path(results_dir, "pooledderep_bins.vs.allreads.covermout.txt")
dereplicated_ids_file = file.path(results_dir, "dereplicated_genomes.ids.txt")
taxonomy_file = file.path(results_dir, "gtdbtk.ar53bac120.summary.tsv")

###############
## 1. normalize coverm mean coverage by sequencing depth
###
###############

# read coverage information for the bins
coverm_norm = normalize_coverm_genome(metadata_file, fastq2bp_file, coverm_outfile)
meancoverage_norm = coverm_norm[["meancoverage_norm"]] %>% 
  tibble::as_tibble(rownames = "genome")
if(!file.exists(file.path(out_dir, "pooledderep_bins.vs.allreads.covermout.meancoverage_norm.txt"))) {
  write.table(meancoverage_norm %>% as.data.frame(),
              file = file.path(out_dir, "pooledderep_bins.vs.allreads.covermout.meancoverage_norm.txt"), 
              row.names = F, col.names = T, sep = "\t", quote = F)
}
# 
relabundance_withinmapped = coverm_norm[["relabundance_withinmapped"]] %>% 
  tibble::as_tibble(rownames = "genome")

#######
# a key decision for aggregated traits was whether to use meancoverage_norm or relabundance_withinmapped
# used relabundance_withinmapped
#######

# add group summaries
# need to take distinct rows as there are multiple fastqs for some samples
# 
sample2metadata_wgroups = read_metadata(metadata_file) %>%
  dplyr::select(sample, treatment, depth, `treatment-length`) %>%
  dplyr::mutate(group1 = paste0(treatment, "_", depth, "_", `treatment-length`),
                group2 = paste0(treatment, `treatment-length`)) %>%
  dplyr::distinct()
## 
### first set of groups: controls from 2021 samples by depth
select_groups1 = sample2metadata_wgroups %>% 
  dplyr::filter(`treatment-length` == "7.5" & treatment == "control") %>% 
  dplyr::pull(group1) %>% 
  unique()
relabundance_withinmapped_bygroup1 = relabundance_withinmapped %>%
  tidyr::pivot_longer(!genome, names_to = "sample", values_to = "relabundance") %>%
  dplyr::left_join(sample2metadata_wgroups, by = c("sample" = "sample")) %>%
  dplyr::filter(group1 %in% select_groups1) %>%
  dplyr::select(genome, relabundance, group1) %>%
  dplyr::group_by(genome, group1) %>%
  dplyr::summarise(mean = mean(relabundance),
                   sd = sd(relabundance)) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_wider(names_from = c(group1), values_from = c(mean, sd))

### second set of groups: controls and heated from 2021 samples
select_groups2 = sample2metadata_wgroups %>% 
  dplyr::filter(`treatment-length` == "7.5") %>% 
  dplyr::pull(group2) %>% 
  unique()

relabundance_withinmapped_bygroup2= relabundance_withinmapped %>%
  tidyr::pivot_longer(!genome, names_to = "sample", values_to = "relabundance") %>%
  dplyr::left_join(sample2metadata_wgroups, by = c("sample" = "sample")) %>%
  dplyr::filter(group2 %in% select_groups2) %>%
  dplyr::select(genome, relabundance, group2) %>%
  dplyr::group_by(genome, group2) %>%
  dplyr::summarise(mean = mean(relabundance),
                   sd = sd(relabundance)) %>%
  dplyr::ungroup() %>%
  tidyr::pivot_wider(names_from = c(group2), values_from = c(mean, sd))

relabundance_withinmapped_bygroup = relabundance_withinmapped_bygroup2 %>%
  dplyr::left_join(relabundance_withinmapped_bygroup1, by = c("genome" = "genome"))
if(!file.exists(file.path(out_dir, "pooledderep_bins.relabundance.mean_sd_2021samples.txt"))) {
  write.table(relabundance_withinmapped_bygroup %>% as.data.frame(),
              file = file.path(out_dir, "pooledderep_bins.relabundance.mean_sd_2021samples.txt"), 
              row.names = F, col.names = T, sep = "\t", quote = F)
}


###############
###############
## 2. finalize microtrait output
##   - update amo and pmo by taxonomy
##   - restrict to dereplicated genomes
###############
###############
# read microtrait output and update for amopmobytaxonomy
# read taxonomy and restrict to dereplicated
dereplicated_ids = read.table(dereplicated_ids_file, sep = "\t", header = T, colClasses = "character", check.names = F, comment.char = "") %>% tibble::as_tibble()
taxonomy = read_gtdbtaxonomy(taxonomy_file)$taxonomy %>%
  dplyr::inner_join(dereplicated_ids, by = c("user_genome" = "id")) %>%
  dplyr::rename(id = user_genome)
taxonomy_cols = colnames(taxonomy)[-1]
  #dplyr::select(id, treatment, depth, date, `treatment-length`, everything())

#write.table(taxonomy, file = file.path(base, "results/set1/", "gtdbtk.ar53bac120.summary-edited.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
# read microtrait output and update for amopmobytaxonomy
mags_microtrait_hmm_matrix.file = file.path(results_dir, "microtrait/soil-column-warming.hmm_matrix.txt")
mags_microtrait_rule_matrix.file = file.path(results_dir, "microtrait/soil-column-warming.rule_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(results_dir, "microtrait/soil-column-warming.trait_matrixatgranularity3.txt")
# read MAG trait data
mags_microtrait_hmm_matrix_orig = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::right_join(taxonomy, by = c("id" = "id"))
mags_microtrait_rule_matrix = read.table(mags_microtrait_rule_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::right_join(taxonomy, by = c("id" = "id"))
mags_microtrait_matrixatgranularity3_orig = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::right_join(taxonomy, by = c("id" = "id"))
## 2321 dRep genomes
################
#### fix amo pmo by lineage
################
amopmo_traits = c("Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
"Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation")
lineage2amopmo.file = file.path(results_dir, "lineage2amopmo.txt")
lineage2amopmo = read.table(lineage2amopmo.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
###### amo/pmo hits
mags_microtrait_amopmotraits_bylineage1 = mags_microtrait_hmm_matrix %>%
  dplyr::select(id, classification, `pmoA-amoA`, `pmoB-amoB`, `pmoC-amoC`) %>%
  dplyr::mutate(sum = `pmoA-amoA` + `pmoB-amoB` + `pmoC-amoC`) %>%
  dplyr::filter(sum != 0) %>%
  dplyr::left_join(lineage2amopmo, by = c("classification" = "lineage")) %>%
  dplyr::select(id, amopmo_traits)
###### the rest
mags_microtrait_amopmotraits_bylineage2 = mags_microtrait_hmm_matrix %>%
  dplyr::select(id, classification, `pmoA-amoA`, `pmoB-amoB`, `pmoC-amoC`) %>%
  dplyr::mutate(sum = `pmoA-amoA` + `pmoB-amoB` + `pmoC-amoC`) %>%
  dplyr::filter(sum == 0) %>%
  dplyr::mutate("Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway" = as.integer(0),
                "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation" = as.integer(0)) %>%
  dplyr::select(id, amopmo_traits)
mags_microtrait_amopmotraits_bylineage = rbind(mags_microtrait_amopmotraits_bylineage1, mags_microtrait_amopmotraits_bylineage2)

mags_microtrait_matrixatgranularity3_final = mags_microtrait_matrixatgranularity3 %>%
  dplyr::select(-amopmo_traits) %>%
  dplyr::left_join(mags_microtrait_amopmotraits_bylineage, by = c("id" = "id")) %>%
  dplyr::rename(`id` = id) %>%
  #dplyr::select(`mag-id`, source, plot, treatment, depth, date, `treatment-length`, 
  #              classification, domain, phylum, class, order, family, genus, species,
  #              count_traits, binary_traits, 
  #              genome_length, mingentime, optimumT)
  dplyr::select(`id`, classification, domain, phylum, class, order, family, genus, species, 
                count_traits, binary_traits, genome_length, mingentime, optimumT)
write.table(mags_microtrait_matrixatgranularity3_final, 
            file = file.path(out_dir, "microtrait/soil-column-warming.trait_matrixatgranularity3.final.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

## finally, build and annotation mega matrix: microtrait + microtrait hmms + additional hmms + additional traits
# this is the output of "hmmhits2traits.R" under additional_hmms folder
bins2additionaltraits.file = "/Users/ukaraoz/Work/soil-column-warming/mg/additional_hmms/bins2additionaltraits.txt"
bins2additionaltraits.temp = read.table(bins2additionaltraits.file, header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble() %>%
  # comes with taxonomy, remove it, it will come from microtrait
  dplyr::select(-classification)
mags_microtrait_hmm.temp = mags_microtrait_hmm_matrix %>%
  dplyr::select(-c("classification", "domain", "phylum", "class", "order", "family", "genus", "species", "source" ))
mags_microtrait_rule_matrix.temp = mags_microtrait_rule_matrix %>%
  dplyr::select(-c("classification", "domain", "phylum", "class", "order", "family", "genus", "species", "source" )) %>%
  dplyr::mutate(across(!id, as.numeric))

bins2traitshmm_megamatrix = mags_microtrait_matrixatgranularity3_final %>%
  dplyr::left_join(mags_microtrait_hmm.temp, by = c("id" = "id")) %>%
  dplyr::left_join(mags_microtrait_rule_matrix.temp, by = c("id" = "id")) %>%
  dplyr::left_join(bins2additionaltraits.temp, by = c("id" = "bin"))
write.table(bins2traitshmm_megamatrix, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traitshmm_megamatrix.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

# select columns of interest for final SuppTable
# a helper file for this is "selecttrait_frommegamatrix_wnormalizednames.txt"
# focus column specifies is the candidate final list
# for now, write everything here
bins2traitshmm_megamatrix.file = file.path(out_dir, "microtrait/soil-column-warming.bins2traitshmm_megamatrix.txt")
bins2traitshmm_megamatrix = read.table(bins2traitshmm_megamatrix.file, header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()
selecttrait_frommegamatrix_wnormalizednames.file = file.path(base, "selecttrait_frommegamatrix_wnormalizednames.txt")
selecttrait_frommegamatrix_wnormalizednames = read.table(selecttrait_frommegamatrix_wnormalizednames.file, header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()

trait2normalizedname <- setNames(selecttrait_frommegamatrix_wnormalizednames$trait, 
                                 selecttrait_frommegamatrix_wnormalizednames$trait_normalized_name)

id_tax_cols = c("id", "classification", "domain", "phylum", "class", "order", "family", "genus", "species")
bins2traits_SuppTable = bins2traitshmm_megamatrix %>%
  dplyr::select(id_tax_cols,
                selecttrait_frommegamatrix_wnormalizednames %>% pull(trait)) %>%
  # binarize count traits
  dplyr::mutate(across(selecttrait_frommegamatrix_wnormalizednames %>% pull(trait), 
                ~binarize_vector(.))) %>%
  dplyr::rename(any_of(trait2normalizedname))

bins2traits_SuppTable_traitfreqs = bins2traits_SuppTable %>%
  summarise(across(selecttrait_frommegamatrix_wnormalizednames %>% pull(trait_normalized_name), sum)) %>%
  t()


write.table(bins2traits_SuppTable, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_SuppTable.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

write.table(bins2traits_SuppTable_traitfreqs, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_freq_SuppTable.xls"), 
            sep = "\t", row.names = T, col.names = T, quote = F)



# N focused
select_cols = c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification) (narG)",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__narH__K00371",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__napA__K02567",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__napB__K02568",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__nirS__nitrite_reductase_nirS",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__nirK__K00368",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__norB__nitric_oxide_reductase_norB",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification) (norC)",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification) (nosZ)",
  "Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation (nxrA)",
  "Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation (nxrB)",
  "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
  "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation (hao)",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration: DNRA (nrfA)",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration: DNRA (nirB)",
  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N: Nitrogen_cycling__nifH__K02588")
bins2traits_SuppTable_Nfocus = bins2traits_SuppTable %>%
  dplyr::select(id_tax_cols, select_cols) %>%
  dplyr::rowwise() %>% 
  dplyr::mutate(total = sum(c_across(select_cols)), .after = species) %>%
  dplyr::filter(total != 0) %>%
  dplyr::ungroup()

bins2traits_SuppTable_Nfocusfreqs = bins2traits_SuppTable_Nfocus %>%
  summarise(across(select_cols, sum)) %>%
  t()

write.table(bins2traits_SuppTable_Nfocus, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_SuppTable_Nfocus.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

write.table(bins2traits_SuppTable_Nfocusfreqs, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_SuppTable_Nfocusfreqs.xls"), 
            sep = "\t", row.names = T, col.names = T, quote = F)

# small molecules focused
select_cols = c("Resource Use:Ammonia scavenging from cyanate",
  "Resource Use:Ammonia scavenging from formamide",
  "Resource Use:Ammonia scavenging from methylamine",
  "Resource Use:Ammonia scavenging from methylamine (mauB)",
  "Resource Use:Ammonia scavenging from nitriles",
  "Resource Use:Ammonia scavenging from urea",
  "Resource Use:Formaldehyde oxidation",
  "Resource Use:Formate oxidation fdh or fdoG",
  "Resource Use:C1 compounds: methanol oxidation (pqq_xoxF_mxaF)",
  "Resource Use:H2 oxidation and/or production",
  "Resource Use:Hydrogen metabolism: nife-group-1",
  "Resource Use:Hydrogen metabolism: nife-group-2ade",
  "Resource Use:Hydrogen metabolism: nife-group-3abd",
  "Resource Use:Hydrogen metabolism: nife-group-4a-g",
  "Resource Use:C1 compounds: CO oxidation (coxL)",
  "Resource Use:Iron metabolism: Iron_cycling__MtrA__MtrA",
  "Resource Use:Iron metabolism: Iron_cycling__MtrB_TIGR03509__MtrB_TIGR03509",
  "Resource Use:Iron metabolism: Iron_cycling__MtrC_TIGR03507__MtrC_TIGR03507",
  "Resource Use:Iron metabolism: Iron_cycling__FoxE__FoxE",
  "Resource Use:Iron metabolism: Iron_cycling__FoxY__FoxY",
  "Resource Use:Iron metabolism: Iron_cycling__FoxZ__FoxZ",
  "Resource Use:Iron metabolism: Iron_cycling__Cyc2_repCluster1__Cyc2_repCluster1",
  "Resource Use:Iron metabolism: Iron_cycling__Cyc2_repCluster2__Cyc2_repCluster2",
  "Resource Use:Iron metabolism: Iron_cycling__Cyc2_repCluster3__Cyc2_repCluster3",
  "Resource Use:Manganese:Manganese_cycling__Manganese_oxidase_K06324__K06324",
  "Resource Use:Manganese:Manganese_cycling__Manganese_oxidase_K22348__K22348",
  "Resource Use:Manganese:Manganese_cycling__Manganese_oxidase_K22349__K22349",
  "Resource Use:Manganese:Manganese_cycling__Manganese_oxidase_K22350__K22350",
  "Resource Use:Methane:Methane_metabolism__pmoA__pmoA",
  "Resource Use:Methane:Methane_metabolism__pmoB__pmoB",
  "Resource Use:Methane:Methane_metabolism__pmoC__pmoC",
  "Resource Use:Nitrile degradation to amides",
  "Resource Use:Aromatics degradation",
  "Resource Use:Aromatics degradation:bcrA__K04114",
  "Resource Use:Aromatics degradation:bcrB__K04113",
  "Resource Use:Aromatics degradation:bcrC__K04112",
  "Resource Use:Aromatics degradation:bcrD__K04115",
  "Resource Use:Aromatics degradation:bsdC__K01612",
  "Resource Use:Aromatics degradation:catA__K03381",
  "Resource Use:Aromatics degradation:ubiX__K03186",
  "Resource Use:Amino acid utilization:4-aminobutyrate aminotransferase and related aminotransferases",
  "Resource Use:Amino acid utilization:Aspartate/tyrosine/aromatic aminotransferase",
  "Resource Use:Amino acid utilization:Branched chain amino acid aminotransferase",
  "Resource Use:Amino acid utilization:class I and II aminotransferase",
  "Resource Use:Amino acid utilization:Histidinol phosphate/aromatic aminotransferase",
  "Resource Use:Amino acid utilization:Phosphoserine aminotransferase",
  "Resource Use:Amino acid utilization:Resource Use:Amino acid utilization:Ornithine/acetylornithine aminotransferase",
  "Resource Use:Amino acid utilization:Serine-pyruvate/archaeal aspartate aminotransferase",
  "Resource Use:S: dsrA__dsrA",
  "Resource Use:S: dsrB__dsrB",
  "Resource Use:S: sulfur_dioxygenase_sdo",
  "Resource Use:S: soxB",
  "Resource Use:S: soxC",
  "Resource Use:S: soxY",
  "Resource Use:S: aprA__aprA",
  "Resource Use:S: sat__K00958",
  "Resource Use:S: cysC",
  "Resource Use:S: cysN",
  "Resource Use:Salvage pathways:ATP-dependent Lon protease",
  "Resource Use:Salvage pathways:Methionine salvage",
  "Resource Use:Salvage pathways:Purine salvage",
  "Resource Use:Salvage pathways:Pyrimidine salvage",
  "Resource Use:Storage compound biosynthesis:cyanophycin",
  "Resource Use:Storage compound biosynthesis:glycogen",
  "Resource Use:Storage compound biosynthesis:glycogen-glgC pathway",
  "Resource Use:Storage compound biosynthesis:PHA/PHB",
  "Resource Use:Storage compound biosynthesis:polyphosphate",
  "Resource Use:Storage compound biosynthesis:TAG",
  "Resource Use:Storage compound biosynthesis:trehalose",
  "Resource Use:Storage compound biosynthesis:trehalose-TPS-TPP",
  "Resource Use:Storage compound biosynthesis:trehalose-treP",
  "Resource Use:Storage compound biosynthesis:trehalose-treS",
  "Resource Use:Storage compound biosynthesis:trehalose-treT",
  "Resource Use:Storage compound biosynthesis:trehalose-TreY-TreZ",
  "Resource Use:Storage compound biosynthesis:trehalose:TPS-TPP (otsB)",
  "Resource Use:Storage compound degradation:cyanophycin",
  "Resource Use:Storage compound degradation:glycogen",
  "Resource Use:Storage compound degradation:PHA/PHB",
  "Resource Use:Storage compound degradation:polyphosphate",
  "Resource Use:Storage compound degradation:TAG",
  "Resource Use:Storage compound degradation:trehalose",
  "Resource Use:Lipid metabolism:esterases",
  "Resource Use:Lipid metabolism:lipases",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate and ethanol",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to acetone",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to alcohols",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to butylene glycol",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to isobutanol",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to lactate and ethanol",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to SCFAs",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation: ethanol_fermentation (acetaldehyde_=>_ethanol)",
  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation: ethanol_fermentation (acetate_=>_acetaldehyde)",
  "Resource Use:Chlorite reduction",
  "Resource Acquisition:Substrate assimilation:P compounds:phosphatase",
  "Resource Acquisition:Substrate assimilation:P compounds:phytase",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate pathway",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate/4-hydroxybutyrate pathway",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:Calvin Cycle",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:carboxysome",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:dicarboxylate-hydroxybutyrate pathway",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive acetyl-CoA pathway",
  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive citric acid pathway")

bins2traits_SuppTable_otherfocus = bins2traits_SuppTable %>%
  dplyr::select(id_tax_cols, select_cols) %>%
  dplyr::rowwise() %>% 
  dplyr::mutate(total = sum(c_across(select_cols)), .after = species) %>%
  dplyr::filter(total != 0) %>%
  dplyr::ungroup()

bins2traits_SuppTable_otherfocusfreqs = bins2traits_SuppTable_otherfocus %>%
  summarise(across(select_cols, sum)) %>%
  t()

write.table(bins2traits_SuppTable_otherfocus, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_SuppTable_otherfocus.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

write.table(bins2traits_SuppTable_otherfocusfreqs, 
            file = file.path(out_dir, "microtrait/soil-column-warming.bins2traits_SuppTable_otherfocusfreqs.xls"), 
            sep = "\t", row.names = T, col.names = T, quote = F)


###############
###############
## 3. weight MAG traits, rules, and hmms by mean coverage
##
###############
###############
all_genomes = meancoverage_norm %>% dplyr::pull(genome)
all_samples = colnames(meancoverage_norm)[-1]
all_traits = c(count_traits, binary_traits)

# 3.1 traits
#all_genomes = rownames(relabundance)
# weight traits by normalized coverage
# weight mingentime and optimumT by relative abundance to keep the scale the same
samples_by_traits = matrix(nrow = length(all_samples), ncol = length(all_traits))
rownames(samples_by_traits) = all_samples
colnames(samples_by_traits) = all_traits
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3_final, by = c("genome" = "id"))
  for(j in 1:length(all_traits)) {
    samples_by_traits[all_samples[i], all_traits[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_traits[j]))
  }
}
samples_by_traits = data.frame(sample = rownames(samples_by_traits), samples_by_traits, check.names = F) %>% tibble::as_tibble()

# weight mingentime and optimumT by relative abundance
genomelength_mgt_ogt_traits = c("genome_length", "mingentime", "optimumT")
samples_by_genomelength_mgt_ogt = matrix(nrow = length(all_samples), ncol = length(genomelength_mgt_ogt_traits))
rownames(samples_by_genomelength_mgt_ogt) = all_samples
colnames(samples_by_genomelength_mgt_ogt) = genomelength_mgt_ogt_traits
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = relabundance_withinmapped %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3_final, by = c("genome" = "id"))
      #%>% dplyr::select(id, all_fastqs[i], mgt_ogt_traits[1])
  for(j in 1:length(genomelength_mgt_ogt_traits)) {
    samples_by_genomelength_mgt_ogt[all_samples[i], genomelength_mgt_ogt_traits[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(genomelength_mgt_ogt_traits[j]))/100
  }
}
samples_by_genomelength_mgt_ogt = data.frame(sample = rownames(samples_by_genomelength_mgt_ogt), samples_by_genomelength_mgt_ogt, check.names = F) %>% tibble::as_tibble()

samples_by_traits = samples_by_traits %>%
  dplyr::left_join(samples_by_genomelength_mgt_ogt, by = c("sample" = "sample"))

write.table(samples_by_traits, 
            file = file.path(out_dir, "microtrait_samples_by_coverageweigthed_trait_matrixatgranularity3.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

###
# weight by relative abundance
###
samples_by_traits_relabundanceweighted = matrix(nrow = length(all_samples), ncol = length(all_traits))
rownames(samples_by_traits_relabundanceweighted) = all_samples
colnames(samples_by_traits_relabundanceweighted) = all_traits
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = relabundance_withinmapped %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_matrixatgranularity3_final, by = c("genome" = "id"))
  for(j in 1:length(all_traits)) {
    samples_by_traits_relabundanceweighted[all_samples[i], all_traits[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_traits[j]))
  }
}
samples_by_traits_relabundanceweighted = data.frame(sample = rownames(samples_by_traits_relabundanceweighted), samples_by_traits_relabundanceweighted, check.names = F) %>% tibble::as_tibble()
samples_by_traits_relabundanceweighted = samples_by_traits_relabundanceweighted %>%
  dplyr::left_join(samples_by_genomelength_mgt_ogt, by = c("sample" = "sample"))

write.table(samples_by_traits_relabundanceweighted, 
            file = file.path(out_dir, "microtrait_samples_by_relabundweigthed_trait_matrixatgranularity3.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)


# 3.2 rules
all_rules = mags_microtrait_rule_matrix %>% select(-c("id", "genome_length", "mingentime", "optimumT", taxonomy_cols)) %>% colnames()
samples_by_rules = matrix(nrow = length(all_samples), ncol = length(all_rules))
rownames(samples_by_rules) = all_samples
colnames(samples_by_rules) = all_rules
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_rule_matrix, by = c("genome" = "id"))
  for(j in 1:length(all_rules)) {
    samples_by_rules[all_samples[i], all_rules[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_rules[j]))
  }
}
samples_by_rules = data.frame(sample = rownames(samples_by_rules), samples_by_rules, check.names = F) %>% tibble::as_tibble()
write.table(samples_by_rules, 
            file = file.path(out_dir, "microtrait_samples_by_coverageweigthed_rule_matrix.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

# 3.3 hmms
all_hmms = mags_microtrait_hmm_matrix %>% select(-c("id", "genome_length", "mingentime", "optimumT", taxonomy_cols)) %>% colnames()
all_hmms = all_hmms[which(all_hmms != "<NA>")]
samples_by_hmms = matrix(nrow = length(all_samples), ncol = length(all_hmms))
rownames(samples_by_hmms) = all_samples
colnames(samples_by_hmms) = all_hmms
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = meancoverage_norm %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(mags_microtrait_hmm_matrix, by = c("genome" = "id"))
  for(j in 1:length(all_hmms)) {
    samples_by_hmms[all_samples[i], all_hmms[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_hmms[j]))
  }
}
samples_by_hmms = data.frame(sample = rownames(samples_by_hmms), samples_by_hmms, check.names = F) %>% tibble::as_tibble()
write.table(samples_by_hmms, 
            file = file.path(out_dir, "microtrait_samples_by_coverageweigthed_hmm_matrix.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

####
## compute it for the additional hmm traits
####
bins2traitshmm_megamatrix = read.table(file.path(out_dir, "microtrait/soil-column-warming.bins2traitshmm_megamatrix.txt"), sep = "\t", check.names = F, header = T, comment.char = "", quote = "") %>% tibble::as_tibble()
all_genomes = relabundance_withinmapped %>% dplyr::pull(genome)
all_samples = colnames(relabundance_withinmapped)[-1]
all_additionaltraits = colnames(bins2traitshmm_megamatrix)[10:4905]

# 3.1 traits
#all_genomes = rownames(relabundance)
# weight traits by normalized coverage
# weight mingentime and optimumT by relative abundance to keep the scale the same
samples_by_additionaltraits = matrix(nrow = length(all_samples), ncol = length(all_additionaltraits))
rownames(samples_by_additionaltraits) = all_samples
colnames(samples_by_additionaltraits) = all_additionaltraits
for(i in 1:length(all_samples)) {
  cat("Sample: ", all_samples[i], "\n")
  temp1 = relabundance_withinmapped %>% 
      dplyr::select(genome, all_samples[i]) %>%
      dplyr::left_join(bins2traitshmm_megamatrix, by = c("genome" = "id"))
  for(j in 1:length(all_additionaltraits)) {
    samples_by_additionaltraits[all_samples[i], all_additionaltraits[j]] = 
      (temp1 %>% dplyr::pull(all_samples[i])) %*% (temp1 %>% dplyr::pull(all_additionaltraits[j]))
  }
}
samples_by_additionaltraits = data.frame(sample = rownames(samples_by_additionaltraits), samples_by_additionaltraits, check.names = F) %>% tibble::as_tibble()

write.table(samples_by_additionaltraits,
            file = file.path(out_dir, "microtrait_samples_by_relabundweigthed_additionaltraits.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)



###############
###############
## 4. metaproteome annotations
## on perlmutter
###############
###############
base = "/global/homes/u/ukaraoz/soil-column-warming"
source(file.path(base, "scripts/misc.R"))

IMGtarball_base = "/global/homes/u/ukaraoz/m3524/soilwarming_IMGtarballs"
metaprot_file = file.path("/global/homes/u/ukaraoz/m3523/soil-column-warming/mg/", "EMSL50964_BrodieAllMAGs_Globals_SC.txt")
metadata_file = file.path(base, "sample2metadata.txt")

sample2metadata = read_metadata(metadata_file)

# pull metaproteome from all metadata, to map colnames to metadata
metaprotsamples = sample2metadata %>% 
  dplyr::filter(`proteome-EMSL-sampleid` != "#N/A") %>% 
  dplyr::select(`proteome-EMSL-sampleid`, plot, treatment, depth, date) %>%
  dplyr::mutate(newname = paste0(treatment, "_", depth, "_", date, "_", plot))
metaprotsamples2rename <- setNames(metaprotsamples$`proteome-EMSL-sampleid`, metaprotsamples$newname)

# this orders it by control/treatment, depth and replicates
metaprotsamples_2018_ordered = sort(grep("2018", names(metaprotsamples2rename), value=T))

########
##### 4.0. threshold based on spectral counts
########

# 122370 orfs; 12430 no match to IMG orfs,
threshold_by_sc = 2
metaprotresults = read_metaprotresults(metaprot_file, sample2metadata, threshold_by_sc)
#metaprot = metaprot$metaprot_nsaf

## get nicely formatted versions of sc and nsaf for Supplementary Tables
metaprot_sc_formatted = metaprotresults[["metaprot"]] %>%
  dplyr::select(Protein, assembly, sample, taxonid, DuplicateProtein, 
                metaprotsamples %>% dplyr::filter(date == "062018") %>% dplyr::pull(`proteome-EMSL-sampleid`)) %>%
  dplyr::rename(any_of(metaprotsamples2rename)) %>%
  dplyr::select(Protein, assembly, sample, taxonid, DuplicateProtein, 
                metaprotsamples_2018_ordered)

metaprot_nsaf_formatted = metaprotresults[["metaprot_nsaf"]] %>%
  dplyr::select(Protein, assembly, sample, taxonid, DuplicateProtein, 
                metaprotsamples %>% dplyr::filter(date == "062018") %>% dplyr::pull(`proteome-EMSL-sampleid`)) %>%
  dplyr::rename(any_of(metaprotsamples2rename)) %>%
  dplyr::select(Protein, assembly, sample, taxonid, DuplicateProtein, 
                metaprotsamples_2018_ordered)

metaprot_threshold_by_sc = metaprotresults[["metaprot_nsaf_thresholdedbysc"]]
metaprot_nsaf =  metaprotresults[["metaprot_nsaf"]]

metaprot = metaprot_threshold_by_sc
metaprot = metaprot %>% 
  dplyr::rename(any_of(metaprotsamples2rename))

metaprot %>% select(metaprotsamples_2018_ordered)
########
##### 4.1. pull and add the orf sequences to the table for microtrait annotation
######## 
# note individual orf sequence files are large
## coassemblies: read_metaprotresults pulls metadata via samples-left merge will give NAs, 
## need to handle coassemblies separately
## for coassemblies, the "orf-file-prefix" will be same as sample
metaprot = metaprot %>%
  dplyr::mutate(`orf-file-prefix` = case_when(is.na(`orf-file-prefix`) ~ paste0(sample, ".slf.prodigal.faa"),
                                              TRUE ~ `orf-file-prefix`))
orf_prefixes = metaprot %>% pull(`orf-file-prefix`) %>% unique()
metaprot_orfseq_list = list()
for(i in 1:length(orf_prefixes)) {
  cat("Processing: ", orf_prefixes[i], "\n")
  metaprot_subselect = metaprot %>% 
    dplyr::filter(`orf-file-prefix` == orf_prefixes[i])
  orf_file = file.path(base, "/annotation/structural/toNikola/gte1kb_scaffolds/", paste0(orf_prefixes[i], ".tab"))
  orfs = read.table(orf_file, sep = "\t", check.names = F, comment.char = "", quote = "") %>% tibble::as_tibble() %>%
    dplyr::rename(orf = V1, seq = V2)
  metaprot_subselect_orf2seq = metaprot_subselect %>%
    dplyr::left_join(orfs, by = c("Protein" = "orf")) %>%
    dplyr::select(sample, taxonid, assembly, Protein, seq)
  metaprot_orfseq_list[[i]] = metaprot_subselect_orf2seq
}
metaprot_orf2seq = metaprot_orfseq_list %>% 
  dplyr::bind_rows()

#write.table(metaprot_orf2seq_fasta %>% as.data.frame(), 
#            file.path(base, paste0("EMSL50964_BrodieAllMAGs_Globals_SC.faa")), 
#            row.names = F, col.names = F, sep = "\t", quote = F)

#########
##### 4.2. annotate with microtrait hmms
#########
hmms = readr::read_delim("https://raw.githubusercontent.com/ukaraoz/microtrait/master/data-raw/microtrait_hmm.txt",
                                       delim = "\t",
                                       col_types = readr::cols(`microtrait_hmm-name` = readr::col_character(),
                                                               `microtrait_hmm-dbxref_kegg` = readr::col_character(),
                                                               `microtrait_hmm-dbxref_ec` = readr::col_character(),
                                                               `microtrait_hmm-dbxref_TC` = readr::col_character(),
                                                               `microtrait_hmm-description` = readr::col_character(),
                                                               `microtrait_hmm-notes` = readr::col_character()
                                                              )
                        )
hmm2rule2traitmapping = hmm2rule2trait()
write.table(hmm2rule2traitmapping, file.path("/global/homes/u/ukaraoz/soil-column-warming", "microtrait_hmm2rule2traitmapping.txt"), sep = "\t", row.names = F, col.names = T, quote = F)


microtrait_domtblout_file = microtrait:::run.hmmsearch(faa_file = file.path(base, paste0("EMSL50964_BrodieAllMAGs_Globals_SC.faa")), hmm = "microtrait", n_threads = 20)
microtrait_domtblout = microtrait:::read.domtblout(microtrait_domtblout_file) %>%
  dplyr::group_by(gene_name) %>% 
  dplyr::slice_min(hmm_evalue, n = 1, with_ties = F) %>%
  dplyr::ungroup()
dbcan_domtblout_file = microtrait:::run.hmmsearch(faa_file = file.path(base, paste0("EMSL50964_BrodieAllMAGs_Globals_SC.faa")), hmm = "dbcan")
dbcan_domtblout = microtrait:::read.domtblout(dbcan_domtblout_file) %>% 
  dplyr::mutate(hmm_name = str_replace_all(hmm_name, ".hmm", "")) %>%
  dplyr::group_by(gene_name) %>% 
  dplyr::slice_min(hmm_evalue, n = 1, with_ties = F) %>%
  dplyr::ungroup()
# 23250 hits to microtrait + dbcan hmms
microtrait_and_dbcan_domtblout_temp = bind_rows(microtrait_domtblout, dbcan_domtblout) %>%
  dplyr::rename("microtrait_hmm_name" = hmm_name) %>%
  dplyr::select(gene_name, microtrait_hmm_name) %>%
  # pull out hmm information
  dplyr::left_join(hmms, by = c("microtrait_hmm_name" = "microtrait_hmm-name")) %>%
  # hmm2rule2traitmapping
  dplyr::left_join(hmm2rule2traitmapping, by = c("microtrait_hmm_name" = "microtrait_hmmsinrule"))
# check multiple hits, pick one, these are all cases with hits to GH and a microtrait-hmm
genes_singlehits = microtrait_and_dbcan_domtblout_temp %>% 
  dplyr::group_by(gene_name, .drop = FALSE) %>% dplyr::count() %>%
  dplyr::filter(n == 1) %>%
  dplyr::pull(gene_name)
genes_multiplehits = microtrait_and_dbcan_domtblout_temp %>% 
  dplyr::group_by(gene_name, .drop = FALSE) %>% dplyr::count() %>%
  dplyr::filter(n != 1) %>%
  dplyr::pull(gene_name)
microtrait_and_dbcan_domtblout1 = microtrait_and_dbcan_domtblout_temp %>% 
  dplyr::filter(gene_name %in% genes_singlehits)
microtrait_and_dbcan_domtblout2 = microtrait_and_dbcan_domtblout_temp %>% 
  dplyr::filter(gene_name %in% genes_multiplehits) %>% 
  dplyr::filter(str_detect(microtrait_hmm_name, "^GH"))
# 23110 orfs annotated with either microtrait or GH
microtrait_and_dbcan_domtblout = dplyr::bind_rows(microtrait_and_dbcan_domtblout1, microtrait_and_dbcan_domtblout2)
save.image(file = file.path(base, "mp_prepare_analysis_input.temp1.RData"))
#save(microtrait_and_dbcan_domtblout, file = file.path(base, "mp_microtrait_and_dbcan_domtblout.temp.rds"))
#########
##### 4.2.1 annotate with additional hmms
#########
# run hmmsearch from shell
# hmm_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/all_additional_hmms.hmm"
# faa_file="/global/homes/u/ukaraoz/soil-column-warming/EMSL50964_BrodieAllMAGs_Globals_SC.faa"
# metadata on what trait each hmm represents
hmm_info_file = "/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/microtrait-candidate-hmms.txt"
hmm_info = read.table(hmm_info_file, header = T, comment.char = "", quote = "", check.names = F, sep = "\t") %>% as_tibble()
redundant_hmms2remove = read.table("/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/hmm_select/redundant_hmms2remove.txt", header = F, comment.char = "", quote = "", sep = "\t")[,1]

additionalhmms_domtblout_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/EMSL50964_BrodieAllMAGs_Globals_SC.faa.domtblout"
# hmmsearch --domtblout ${additionalhmms_domtblout_file} --cpu 20 --noali --cut_tc ${hmm_file} ${faa_file} > /dev/null
additionalhmms_domtblout.temp = microtrait:::read.domtblout(additionalhmms_domtblout_file) %>%
  dplyr::filter(!(hmm_name %in% redundant_hmms2remove)) %>%
  dplyr::group_by(gene_name) %>% 
  dplyr::slice_min(hmm_evalue, n = 1, with_ties = F) %>%
  dplyr::ungroup()

# format it like above
additionalhmms_domtblout = additionalhmms_domtblout.temp %>%
  # pull out hmm information
  dplyr::left_join(hmm_info, by = c("hmm_name" = "hmm")) %>%
  dplyr::select(gene_name.x, hmm_name, final_microtrait_trait) %>%
  dplyr::rename(gene_name = `gene_name.x`, 
                additional_hmm_name = hmm_name,
                `additional_hmm_final_microtrait_trait` = `final_microtrait_trait`)
write.table(additionalhmms_domtblout, "/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/EMSL50964_BrodieAllMAGs_Globals_SC.faa.domtblout.tab", sep = "\t", row.names = F, col.names = T, quote = F)

#########
##### 4.2.2 annotate with the whole dbcan
#########
# run hmmsearch from shell
#hmm_dbCAN_file=/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/dbCAN-HMMdb-V13.txt
#faa_file="/global/homes/u/ukaraoz/soil-column-warming/EMSL50964_BrodieAllMAGs_Globals_SC.faa"
dbCAN_domtblout_file="/global/homes/u/ukaraoz/soil-column-warming/binning/additional_hmms/EMSL50964_BrodieAllMAGs_Globals_SC.faa.dbCAN.domtblout"
#hmmsearch --domtblout ${dbCAN_domtblout_file} --cpu 5 --noali ${hmm_dbCAN_file} ${faa_file} > /dev/null
dbCAN_domtblout.temp = microtrait:::read.domtblout(dbCAN_domtblout_file) %>%
  dplyr::filter(!(hmm_name %in% redundant_hmms2remove)) %>%
  dplyr::group_by(gene_name) %>% 
  dplyr::slice_min(hmm_evalue, n = 1, with_ties = F) %>%
  dplyr::ungroup()
dbCAN_domtblout = dbCAN_domtblout.temp %>%
  # pull out hmm information
  dplyr::select(gene_name, hmm_name) %>%
  dplyr::rename(dbCAN_hmm_name = hmm_name) %>%
  dplyr::mutate("dbCAN_hmm_name" = sub(".hmm", "", dbCAN_hmm_name))


#########
##### 4.3. pull IMG annotations
#########
taxon_ids = metaprot %>% dplyr::filter(taxonid != "") %>% pull(taxonid) %>% unique()
metaprot_IMGannotation_list = list()
for(i in 1:length(taxon_ids)) {
  cat("Processing taxon_id: ", taxon_ids[i], "\n")
  metaprot_subselect = metaprot %>% 
    dplyr::filter(taxonid == taxon_ids[i])
  geneproduct_file = file.path(IMGtarball_base, taxon_ids[i], paste0(taxon_ids[i], ".a.gene_product.txt"))
  geneproduct = read.table(geneproduct_file, sep = "\t", check.names = F, comment.char = "", quote = "") %>% tibble::as_tibble() %>%
    dplyr::rename(orf = V1, gene_product = V2, gene_product_source = V3)

  metaprot_IMGannotation = metaprot_subselect %>%
    dplyr::left_join(geneproduct, by = c("Protein" = "orf")) %>%
    dplyr::select(sample, taxonid, Protein, gene_product, gene_product_source)
  metaprot_IMGannotation_list[[taxon_ids[i]]] = metaprot_IMGannotation
}
metaprot_IMGannotation_hits = metaprot_IMGannotation_list %>% 
  dplyr::bind_rows() %>%
  dplyr::rename(`img-gene_product` = gene_product, 
                `img-gene_product_source` = gene_product_source) %>%
  dplyr::select(-sample, -taxonid)
save.image(file = file.path(base, "mp_prepare_analysis_input.temp2.RData"))

load(file.path(base, "mp_prepare_analysis_input.temp2.RData"))
#########
##### 4.4. merge all annotations  microtrait, IMG, additional hmms, and dbCAN
#########
# some stats on annotated orfs
allorfs = metaprot %>% select(Protein) # 122370
orfs_annotatedwmicrotrait= microtrait_and_dbcan_domtblout %>% pull(gene_name) # 23110
orfs_annotatedwIMG = metaprot_IMGannotation_hits %>% dplyr::filter(!is.na(`img-gene_product`)) %>% pull(Protein) # 77782
orfs_annotatedwadditionalhmms = additionalhmms_domtblout %>% pull(gene_name)
orfs_annotatedwdbCAN = dbCAN_domtblout %>% pull(gene_name)

allannotated = unique(c(orfs_annotatedwmicrotrait, orfs_annotatedwIMG, orfs_annotatedwadditionalhmms, orfs_annotatedwdbCAN)) # 85289
# unannotated: 
orf2annotations = allorfs %>% 
  dplyr::full_join(microtrait_and_dbcan_domtblout, by = c("Protein" = "gene_name")) %>%
  dplyr::full_join(metaprot_IMGannotation_hits, by = c("Protein" = "Protein")) %>%
  dplyr::full_join(additionalhmms_domtblout, by = c("Protein" = "gene_name")) %>%
  dplyr::full_join(dbCAN_domtblout, by = c("Protein" = "gene_name"))

##### microtrait_and_dbcan_domtblout %>%
#####   dplyr::full_join(metaprot_IMGannotation_hits, by = c("gene_name" = "Protein"))

# just like for additional hmms below, create an object for microtrait hmms
metaprot_wannotations_microtrait_and_dbcanhmms = metaprot %>% 
  dplyr::left_join(microtrait_and_dbcan_domtblout, by = c("Protein" = "gene_name")) %>%
  dplyr::select(Protein, microtrait_hmm_name, `microtrait_hmm-dbxref_kegg`,                                  
    `microtrait_hmm-dbxref_ec`, `microtrait_hmm-dbxref_TC`, `microtrait_hmm-description`, `microtrait_hmm-notes`, `microtrait_rule-name`, `microtrait_trait-name3`,
    metaprotsamples %>% pull(newname)) %>%
  dplyr::filter(!is.na(`microtrait_hmm_name`))

### aggregate across hmms
metaprot_sp_by_hmms_microtrait_and_dbcanhmms = metaprot_wannotations_microtrait_and_dbcanhmms %>%
  dplyr::select(-c("Protein", "microtrait_hmm-dbxref_kegg", "microtrait_hmm-dbxref_ec", "microtrait_hmm-dbxref_TC", "microtrait_hmm-description", "microtrait_hmm-notes", "microtrait_rule-name", "microtrait_trait-name3")) %>%
  dplyr::mutate_at(vars(-`microtrait_hmm_name`), funs(ifelse(. == "", 0, as.numeric(.)))) %>%
  #dplyr::filter(`microtrait_or_img` == trait) %>%
  dplyr::group_by(microtrait_hmm_name) %>% 
  dplyr::summarise(norfs = n(), across(everything(), sum)) %>%
  dplyr::ungroup() %>%
  # hmms has metadata about microtrait hmms
  dplyr::left_join(hmms, by = c("microtrait_hmm_name" = "microtrait_hmm-name")) %>%
  dplyr::select(microtrait_hmm_name, "microtrait_hmm-dbxref_kegg", "microtrait_hmm-dbxref_ec", "microtrait_hmm-dbxref_TC", "microtrait_hmm-description", "microtrait_hmm-notes", everything())

# now, have what we need
# 122370
metaprot_wannotations = metaprot %>% 
  dplyr::left_join(orf2annotations, by = c("Protein" = "Protein")) %>%
  dplyr::select(Protein, `microtrait_trait-name3`, `img-gene_product`, `img-gene_product_source`,
                `additional_hmm_name`,  `additional_hmm_final_microtrait_trait`, `dbCAN_hmm_name`,
                metaprotsamples %>% pull(newname))

#########
##### 4.5. start quantifying the traits
##### this is aggregating by microtrait traits + IMG -turned out to be too coarse
#########
metaprot_wannotations_orf2manytraits = metaprot_wannotations %>%
  # gene 2 trait is one to many
  tidyr::separate_longer_delim(`microtrait_trait-name3`, delim = "/") %>%
  # additional hmms first, then microtrait

  dplyr::mutate(annotation_consolidated = 
                  case_when(is.na(`additional_hmm_name`) == F ~ `additional_hmm_final_microtrait_trait`,
                            is.na(`additional_hmm_name`) == T & is.na(`microtrait_trait-name3`) == F ~ `microtrait_trait-name3`,
                            is.na(`additional_hmm_name`) == T & is.na(`microtrait_trait-name3`) == T & is.na(`dbCAN_hmm_name`) == F ~ `dbCAN_hmm_name`,
                            is.na(`additional_hmm_name`) == T & is.na(`microtrait_trait-name3`) == T & is.na(`dbCAN_hmm_name`) == T & is.na(`img-gene_product`) == F ~ `img-gene_product`,
                            TRUE ~ "unknown function")) %>% 
  dplyr::select(Protein, annotation_consolidated, `microtrait_trait-name3`, `img-gene_product`, `img-gene_product_source`, `additional_hmm_name`, `additional_hmm_final_microtrait_trait`, `dbCAN_hmm_name`, everything())

  #dplyr::mutate(annotation_consolidated = 
  #                case_when(is.na(`microtrait_trait-name3`) == F ~ `microtrait_trait-name3`,
  #                          is.na(`microtrait_trait-name3`) == T & is.na(`img-gene_product`) == F ~ `img-gene_product`,
  #                          is.na(`microtrait_trait-name3`) == T & is.na(`img-gene_product`) == T & is.na(`additional_hmm_name`) == F ~ `additional_hmm_final_microtrait_trait`,
  #                          is.na(`microtrait_trait-name3`) == T & is.na(`img-gene_product`) == T & is.na(`additional_hmm_name`) == T & is.na(`dbCAN_hmm_name`) == F ~ `dbCAN_hmm_name`,
  #                          TRUE ~ "unknown function")) %>% 
  #dplyr::select(Protein, annotation_consolidated, `microtrait_trait-name3`, `img-gene_product`, `img-gene_product_source`, `additional_hmm_name`, `additional_hmm_final_microtrait_trait`, `dbCAN_hmm_name`, everything())

### aggregate across traits
metaprot_sp_by_traits = metaprot_wannotations_orf2manytraits %>%
  dplyr::select(-c("Protein", "microtrait_trait-name3", "img-gene_product", "img-gene_product_source",
                   "additional_hmm_name", "additional_hmm_final_microtrait_trait", "dbCAN_hmm_name")) %>%
  dplyr::mutate_at(vars(-annotation_consolidated), funs(ifelse(. == "", 0, as.numeric(.)))) %>%
  #dplyr::filter(`microtrait_or_img` == trait) %>%
  dplyr::group_by(annotation_consolidated) %>% 
  dplyr::summarise(across(everything(), sum)) %>%
  dplyr::ungroup()

all_detected_traits = metaprot_wannotations_orf2manytraits %>% 
  dplyr::filter(!is.na(`annotation_consolidated`)) %>%
  dplyr::group_by(`annotation_consolidated`) %>%
  dplyr::summarise(frequency = n()) %>%
  dplyr::arrange(desc(frequency))

########
##### 4.5.1 for additional hmms + dbCAN
########
# additional hmms count in the final list: 204
## additionalhmms_domtblout %>% pull(additional_hmm_name) %>% unique() %>% length()
# dbCAN hmms count in the final list: 601
## dbCAN_domtblout %>% pull(dbCAN_hmm_name) %>% unique() %>% length()
# hmm counts in the consolidated: 798
## additionalhmms_dbCAN_consolidated %>% pull(hmm_consolidated) %>% unique() %>% length()
additionalhmms_dbCAN_consolidated = additionalhmms_domtblout %>%
  dplyr::full_join(dbCAN_domtblout, by = c("gene_name" = "gene_name")) %>%
  dplyr::mutate(hmm_consolidated = case_when(is.na(`additional_hmm_name`) == F ~ `additional_hmm_name`,
                                             is.na(`additional_hmm_name`) == T & is.na(`dbCAN_hmm_name`) == F ~ `dbCAN_hmm_name`,
                                             TRUE ~ "unknown function")) %>%
  dplyr::mutate(annotation_consolidated = case_when(is.na(`additional_hmm_final_microtrait_trait`) == F ~ `additional_hmm_final_microtrait_trait`,
                                                    is.na(`additional_hmm_final_microtrait_trait`) == T & is.na(`dbCAN_hmm_name`) == F ~ `dbCAN_hmm_name`,
                                                    TRUE ~ "unknown function")) %>%
  dplyr::select(gene_name, hmm_consolidated, annotation_consolidated, additional_hmm_name, additional_hmm_final_microtrait_trait, dbCAN_hmm_name)
  
metaprot_wannotations_additionalhmms_dbCAN = metaprot %>% 
  dplyr::left_join(additionalhmms_dbCAN_consolidated, by = c("Protein" = "gene_name")) %>%
  dplyr::select(Protein, hmm_consolidated, annotation_consolidated, additional_hmm_name,  
                additional_hmm_final_microtrait_trait, dbCAN_hmm_name,
                metaprotsamples_2018_ordered) %>%
  dplyr::filter(!is.na(`hmm_consolidated`))

### aggregate across hmms
metaprot_sp_by_hmms_additionalhmms_dbCAN = metaprot_wannotations_additionalhmms_dbCAN %>%
  dplyr::select(-c("Protein", "annotation_consolidated", "additional_hmm_name", "additional_hmm_final_microtrait_trait", "dbCAN_hmm_name")) %>%
  dplyr::mutate_at(vars(-`hmm_consolidated`), funs(ifelse(. == "", 0, as.numeric(.)))) %>%
  #dplyr::filter(`microtrait_or_img` == trait) %>%
  dplyr::group_by(hmm_consolidated) %>% 
  dplyr::summarise(norfs = n(), across(everything(), sum)) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(hmm_info, by = c("hmm_consolidated" = "hmm")) %>%
  dplyr::select(hmm_consolidated, gene_name, everything())

#### NOT USED
### aggregate across traits
#####
metaprot_sp_by_traits_additionalhmms_dbCAN = metaprot_wannotations_additionalhmms_dbCAN %>%
  dplyr::select(-c("Protein", "hmm_consolidated", "additional_hmm_name", "additional_hmm_final_microtrait_trait", "dbCAN_hmm_name")) %>%
  dplyr::mutate_at(vars(-`annotation_consolidated`), funs(ifelse(. == "", 0, as.numeric(.)))) %>%
  dplyr::group_by(`annotation_consolidated`,) %>% 
  dplyr::summarise(norfs = n(), across(everything(), sum)) %>%
  dplyr::ungroup()

##### THIS IS THE FINAL SUPP TABLE ############
# for final hmm level traits, want to merge additional and microtrait hmm
# additional hmms + dbCAN takes precedence to microtrait hmm
final_ST_hmm_consolidated = additionalhmms_dbCAN_consolidated %>%
  dplyr::full_join(microtrait_and_dbcan_domtblout, by = c("gene_name" = "gene_name")) %>%
  dplyr::mutate(hmm_consolidated = case_when(is.na(`hmm_consolidated`) == F ~ `hmm_consolidated`,
                                             is.na(`hmm_consolidated`) == T & is.na(`microtrait_hmm_name`) == F ~ `microtrait_hmm_name`,
                                             TRUE ~ "unknown function"))
cols_select = setdiff(colnames(final_ST_hmm_consolidated), "gene_name")
metaprot_wfinal_ST_hmm_consolidated = metaprot %>% 
  dplyr::left_join(final_ST_hmm_consolidated, by = c("Protein" = "gene_name")) %>%
  dplyr::select(Protein, cols_select,
                metaprotsamples_2018_ordered) %>%
  dplyr::filter(!is.na(`hmm_consolidated`))


### aggregate across hmms
# first make a temporary hmminfo object
hmminfo_temp1 = hmm_info %>% 
  dplyr::filter(!(order %in% c(114, 117))) %>%
  dplyr::select(hmm, gene_description) %>%
  # these are duplicated hmms, remove one
  dplyr::mutate(`microtrait_hmm-dbxref_kegg` = NA,
                `microtrait_hmm-dbxref_ec` = NA)

# these are already covered in additional hmms
hmm2ignore = c("aprA", "aprB", "arrA", "asrA", "asrB", "asrC", "comA", "comC", 
"dsrA", "dsrB", "dsrC", "dsrD", "dsrE", "dsrF", "dsrH", "dsrJ",
"dsrK", "dsrO", "dsrP", "dsrR", "dsrS", "npr", "soxA", "soxB", 
"soxC", "soxD", "soxX", "soxY", "soxZ")
hmminfo_temp2 = hmms %>% 
  dplyr::filter(!(`microtrait_hmm-name` %in% hmm2ignore)) %>%
  dplyr::select(`microtrait_hmm-name`, 
                `microtrait_hmm-description`,
                `microtrait_hmm-dbxref_kegg`,
                `microtrait_hmm-dbxref_ec`) %>%
  dplyr::rename(hmm = `microtrait_hmm-name`,
                gene_description = `microtrait_hmm-description`)
hmminfo_temp = rbind(hmminfo_temp1, hmminfo_temp2)
#hmminfo_temp = metaprot_wfinal_ST_hmm_consolidated %>% dplyr::select(cols_select)

# now aggregate across hmms
metaprot_finalST_sp_by_hmm_consolidated_microtraitANDadditionalHMMs = metaprot_wfinal_ST_hmm_consolidated %>%
  # ignore dbCAN subfamilies
  dplyr::filter(!str_detect(hmm_consolidated, "GH.*_|AA.*_|CBM.*_|PL.*_")) %>%
  dplyr::select(hmm_consolidated, metaprotsamples_2018_ordered) %>%
  dplyr::mutate_at(vars(-`hmm_consolidated`), funs(ifelse(. == "", 0, as.numeric(.)))) %>%
  #dplyr::filter(`microtrait_or_img` == trait) %>%
  dplyr::group_by(hmm_consolidated) %>% 
  dplyr::summarise(norfs = n(), across(everything(), sum)) %>%
  dplyr::ungroup() %>%
  dplyr::left_join(hmminfo_temp, by = c("hmm_consolidated" = "hmm")) %>%
  # add info columns
  dplyr::rowwise() %>% 
  dplyr::mutate(control_sum = sum(c_across(grep("control", metaprotsamples_2018_ordered, value = T))),
                heated_sum = sum(c_across(grep("heated", metaprotsamples_2018_ordered, value = T))),
                all_sum = sum(c_across(metaprotsamples_2018_ordered)),
                nonzero_samples = sum(c_across(metaprotsamples_2018_ordered)!=0)
                ) %>%
  dplyr::select(hmm_consolidated, gene_description, norfs, all_sum, nonzero_samples, control_sum, heated_sum, 
                "microtrait_hmm-dbxref_kegg", "microtrait_hmm-dbxref_ec", metaprotsamples_2018_ordered)


# *_sp_ has trait or hmm level, aggregated
# we need hmm level because of bundling effect
# others have orf level data
metaprot_annotated_results = list(metaprot_sc_formatted = metaprot_sc_formatted,
                                  metaprot_nsaf_formatted = metaprot_nsaf_formatted,
                                  metaprot_finalST_sp_by_hmm_consolidated_microtraitANDadditionalHMMs = metaprot_finalST_sp_by_hmm_consolidated_microtraitANDadditionalHMMs,
                                  metaprot_finalST_sp_by_orf_consolidated_microtraitANDadditionalHMMs = metaprot_wfinal_ST_hmm_consolidated,
                                  metaprot_sp_by_traits = metaprot_sp_by_traits,
                                  metaprot_wannotations_orf2manytraits = metaprot_wannotations_orf2manytraits,
                                  all_detected_traits = all_detected_traits,
                                  metaprot_wannotations_additionalhmms_dbCAN = metaprot_wannotations_additionalhmms_dbCAN,
                                  metaprot_sp_by_hmms_microtrait_and_dbcanhmms = metaprot_sp_by_hmms_microtrait_and_dbcanhmms,
                                  metaprot_sp_by_hmms_additionalhmms_dbCAN = metaprot_sp_by_hmms_additionalhmms_dbCAN,
                                  metaprot_sp_by_traits_additionalhmms_dbCAN = metaprot_sp_by_traits_additionalhmms_dbCAN)
saveRDS(metaprot_annotated_results, file = file.path(base, "metaprot_threshold_by_sc_annotated_results.rds"))
