#########
### test trait enrichment at bin level using bins that respond to treatment / depth
### input 1: bin responses (from bins_diffabundance.R)
### input 2: trait profiles
#########
library(dplyr)
library(tibble)
library(stringr)
library(pheatmap)
library(ComplexHeatmap)
library(ggplot2)
library(microtrait)
library(reshape)

base = "/Users/ukaraoz/Work/soil-column-warming/mg"
out_dir = file.path(base, "results")
source(file.path(base, "scripts/misc.R"))

#####################
# read input data
#####################
metadata_file = file.path(base, "sample2metadata.txt")
genomeabundance_lme_results_file = file.path(out_dir, "genomeabundance_lme_results.txt")
mags_microtrait_matrixatgranularity3_file = file.path(out_dir, "microtrait/soil-column-warming.trait_matrixatgranularity3.final.txt")
taxonomy_cols = get_taxonomy_cols()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
other_traits = c("genome_length", "mingentime", "optimumT")

hmm_info_file = "/Users/ukaraoz/Work/soil-column-warming/mg/additional_hmms/microtrait-candidate-hmms.txt"
hmm_info = read.table(hmm_info_file, header = T, comment.char = "", quote = "", check.names = F, sep = "\t") %>% as_tibble()
hmm_info = hmm_info[1:486,]

# make sure dbCANs and any other count traits not included. They are not binary and break the logic
select_traits = c("Resource Use:Ammonia scavenging from cyanate",
                  "Resource Use:Nitrile degradation to amides",
                  "Resource Use:Ammonia scavenging from cyanate",
                  "Resource Use:Ammonia scavenging from formamide",
                  "Resource Use:Ammonia scavenging from methylamine",
                  "Resource Use:Ammonia scavenging from nitriles",
                  "Resource Use:Ammonia scavenging from urea",
                  "Fermentation__acs__K01895",
                  "C1_metabolism__methanol_dehydrogenase_pqq_xoxF_mxaF__methanol_dehydrogenase_pqq_xoxF_mxaF",
                  "mxaF", "mxaI", "mdh",
                  "acss",
                  "Resource Use:aerobic CO oxidation", #coxL
                  "Resource Use:Formate oxidation", 
                  #"Resource Use:Formate oxidation subunits",
                  "Resource Use:Formate oxidation fdh",
                  "Resource Use:Formate oxidation fdoG", # = fdhF in microtrait-hmms
                  # not detected in this dataset
                  # "Resource Use:Formate oxidation with coenzyme F420 reducing formate dehydrogenase",
                  # "Resource Use:Formate oxidation formate dehydrogenase (NADP+ dependent)",
                  "Resource Use:Formaldehyde oxidation direct",
                  "Resource Use:Formaldehyde oxidation glutathione pathway",
                  "Resource Use:Formaldehyde oxidation THMPT pathway",
                  "Resource Use:Formaldehyde oxidation mycothiol pathway",
                  "Resource Use:Formaldehyde oxidation",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:Calvin Cycle",                       
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate/4-hydroxybutyrate pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:dicarboxylate-hydroxybutyrate pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive acetyl-CoA pathway",       
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive citric acid pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:carboxysome",
                  #"dbCANV13.CE1", "dbCANV13.CE4", "dbCANV13.CE8", "dbCANV13.CE12", "dbCANV13.CE13",
                  "Nitrogen_cycling__nosZ__K00376",
                  "norB", "nirK",
                  "narG_or_napA",
                  "narB_or_nasA",
                  "nxrA_or_nxrB",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
                  "mmoX", "mmoY", "mmoZ", "mmoC", "mmoD",
                  "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
                  # nitrogen fixation
                  "dinitrogen->ammonia_partial",
                  "nifD", "nifK", "nifH", "anfG", 
                  "vnfDGKH_or",
                  "mcrA", "mcrB", "mcrG",
                  "glyA",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:ED pathway",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:EMP pathway",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:fructose degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:fucose degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:maltose degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:galactose degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:mannose degradation", 
                  "Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:trehalose degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:sugar acid degradation:galacturonate degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:sugar acid degradation:glucuronate degradation",
                  "Resource Acquisition:Substrate degradation:simple compound degradation:alcohol degradation:glycerol degradation",     
                  "Resource Acquisition:Substrate degradation:simple compound degradation:phenol degradation:resorcinol degradation",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation pathway",             
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methanol oxidation pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with serine pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with RuMP pathway", 
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:PHB cycle",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:H4MPT pathway",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:H4F pathway",
                  "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to aspartate",
                  "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamate",
                  "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamine", 
                  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis",
                  "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis",
                  "hydrogenotrophic methanogenesis_key",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:cellulose breakdown",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:chitin breakdown",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:heteromannan breakdown",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:mixed linkage glucan breakdown",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:xylan and heteroxylan breakdown",
                  # "Resource Acquisition:Substrate degradation:complex carbohydrate depolymerization:xyloglucan breakdown",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:TCA cycle",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex I",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex II",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex IV",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:glyoxylate cycle",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:nonoxidative pentose phosphate pathway",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:oxidative pentose phosphate pathway",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate and ethanol",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to SCFAs",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to acetone",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to alcohols",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to butylene glycol",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to isobutanol",
                  "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to lactate and ethanol",
                  "Resource Use:H2 oxidation and/or production",
                  "Resource Use:Complex carbon degradation:Amylolytic enzymes",
                  "Resource Use:Complex carbon degradation:Cellulose degrading",
                  "Resource Use:Complex carbon degradation:Chitin degrading",
                  "Resource Use:Complex carbon degradation:Endohemicellulases",
                  "Resource Use:Complex carbon degradation:Hemicullulose debranching",
                  "Resource Use:Complex carbon degradation:Other oligosaccharide degrading",
                  "Resource Use:Amino acid utilization:Resource Use:Amino acid utilization:Ornithine/acetylornithine aminotransferase",
                  "Resource Use:Amino acid utilization:class I and II aminotransferase",
                  "Resource Use:Fatty acid degradation",
                  "Resource Use:Lipid metabolism:lipases",
                  "Resource Use:Salvage pathways:ATP-dependent Lon protease",
                  "Resource Use:Salvage pathways:Methionine salvage",
                  "Resource Use:Salvage pathways:Purine salvage",
                  "Resource Use:Salvage pathways:Pyrimidine salvage",
                  "Resource Use:Storage compound biosynthesis:PHA/PHB",
                  "Resource Use:Storage compound biosynthesis:TAG",
                  "Resource Use:Storage compound biosynthesis:cyanophycin",
                  "Resource Use:Storage compound biosynthesis:glycogen-glgC pathway",
                  "Resource Use:Storage compound biosynthesis:glycogen-glgE pathway",
                  "Resource Use:Storage compound biosynthesis:glycogen",
                  "Resource Use:Storage compound biosynthesis:polyphosphate",
                  "Resource Use:Storage compound biosynthesis:trehalose-TPS-TPP",
                  "Resource Use:Storage compound biosynthesis:trehalose-TreY-TreZ",
                  "Resource Use:Storage compound biosynthesis:trehalose-treS",
                  "Resource Use:Storage compound biosynthesis:trehalose-treP",
                  "Resource Use:Storage compound biosynthesis:trehalose-treT",
                  "Resource Use:Storage compound biosynthesis:trehalose",
                  "Resource Use:Storage compound degradation:PHA/PHB",
                  "Resource Use:Storage compound degradation:TAG",
                  "Resource Use:Storage compound degradation:cyanophycin",
                  "Resource Use:Storage compound degradation:glycogen",
                  "Resource Use:Storage compound degradation:polyphosphate",
                  "Resource Use:Storage compound degradation:trehalose"
                  )

# pyrimidine_salvage:dTTP:dTDP->dTTP__ndk__K00940 has character error
select_traits = c(select_traits, binary_traits, setdiff(hmm_info %>% pull(column_header), "pyrimidine_salvage:dTTP:dTDP->dTTP__ndk__K00940"))

genomeabundance_lme_results = read.table(genomeabundance_lme_results_file, sep = "\t", header = T, check.names = F, colClasses = "character", comment.char = "") %>% tibble::as_tibble() %>%
  dplyr::select(-contains(c('sign_', 'pattern_')))

mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3_file, sep = "\t", header = T, check.names = F, colClasses = "character", comment.char = "") %>% tibble::as_tibble() %>%
  dplyr::select(-taxonomy_cols) %>%
  dplyr::mutate(across(c(count_traits, binary_traits, other_traits), as.integer))

# read the mega annotation matrix
bins2traitshmm_megamatrix = read.table(file.path(out_dir, "microtrait/soil-column-warming.bins2traitshmm_megamatrix.txt"), sep = "\t", check.names = F, header = T, comment.char = "", quote = "") %>% tibble::as_tibble() %>%
  dplyr::mutate(`narG_or_napA` = case_when(((`narG` == 1) |
                                            (`napA` == 1)) ~ 1,
                                    TRUE ~0)) %>%
  dplyr::mutate(`narB_or_nasA` = case_when(((`narB` == 1) |
                                            (`nasA` == 1)) ~ 1,
                                    TRUE ~0)) %>%
  dplyr::mutate(`nxrA_or_nxrB` = case_when(((`Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA` == 1) |
                                            (`Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB` == 1)) ~ 1,
                                    TRUE ~0)) %>%
  # formate oxidation requires some work
  # represent the following
  # fdh = frm1, fdhF = frm2, frm3 (is is relevant at all?) in Diamond et al.
  # not detected in this dataset
  # dplyr::mutate(`Resource Use:Formate oxidation with coenzyme F420 reducing formate dehydrogenase` = 
  #                   case_when(((`fdhAF420` == 1) |
  #                              (`fdhBF420` == 1)) ~ 1,
  #                               TRUE ~0)) %>%
  # # not detected in this dataset
  # dplyr::mutate(`Resource Use:Formate oxidation formate dehydrogenase (NADP+ dependent)` = 
  #                   case_when(((`fdh.NADP+A` == 1) |
  #                              (`fdh.NADP+B` == 1)) ~ 1,
  #                               TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Formate oxidation` = 
                    case_when((`Resource Use:Formate oxidation fdh or fdoG` == 1) ~ 1,
                                TRUE ~0)) %>%
  dplyr::mutate(`classification1` = 
        case_when(stringr::str_starts(classification, "d__Archaea;p__Thermoplasmatota") ~ "Thermoplasmatota",
                  stringr::str_starts(classification, "d__Archaea;p__Thermoproteota") ~ "Thermoproteota",
                  stringr::str_starts(classification, "d__Bacteria;p__Acidobacteriota") ~ "Acidobacteriota",
                  stringr::str_starts(classification, "d__Bacteria;p__Actinobacteriota") ~ "Actinobacteriota",
                  stringr::str_starts(classification, "d__Bacteria;p__Armatimonadota") ~ "Armatimonadota",
                  stringr::str_starts(classification, "d__Bacteria;p__Bacteroidota") ~ "Bacteroidota",
                  stringr::str_starts(classification, "d__Bacteria;p__CSP1-3") ~ "CSP1-3",
                  stringr::str_starts(classification, "d__Bacteria;p__Chlamydiota") ~ "Chlamydiota",
                  stringr::str_starts(classification, "d__Bacteria;p__Chloroflexota") ~ "Chloroflexota",
                  stringr::str_starts(classification, "d__Bacteria;p__Cyanobacteria") ~ "Cyanobacteria",
                  stringr::str_starts(classification, "d__Bacteria;p__Desulfobacterota_B") ~ "Desulfobacterota_B",
                  stringr::str_starts(classification, "d__Bacteria;p__Dormibacterota") ~ "Dormibacterota",
                  stringr::str_starts(classification, "d__Bacteria;p__Eisenbacteria") ~ "Eisenbacteria",
                  stringr::str_starts(classification, "d__Bacteria;p__Eremiobacterota") ~ "Eremiobacterota",
                  stringr::str_starts(classification, "d__Bacteria;p__Firmicutes") ~ "Firmicutes",
                  stringr::str_starts(classification, "d__Bacteria;p__Gemmatimonadota") ~ "Gemmatimonadota",
                  stringr::str_starts(classification, "d__Bacteria;p__Methylomirabilota") ~ "Methylomirabilota",
                  stringr::str_starts(classification, "d__Bacteria;p__Myxococcota") ~ "Myxococcota",
                  stringr::str_starts(classification, "d__Bacteria;p__Nitrospirota") ~ "Nitrospirota",
                  stringr::str_starts(classification, "d__Bacteria;p__Patescibacteria") ~ "Patescibacteria",
                  stringr::str_starts(classification, "d__Bacteria;p__Planctomycetota") ~ "Planctomycetota",
                  stringr::str_starts(classification, "d__Bacteria;p__Proteobacteria;c__Alphaproteobacteria") ~ "Alphaproteobacteria",
                  stringr::str_starts(classification, "d__Bacteria;p__Proteobacteria;c__Gammaproteobacteria") ~ "Gammaproteobacteria",
                  stringr::str_starts(classification, "d__Bacteria;p__Verrucomicrobiota") ~ "Verrucomicrobiota",
                  TRUE ~ "OTHER")) %>%
  dplyr::select(id, classification, classification1, everything())


# rename the columns to make sure they start with a character
old_names = c("062014_10-20", "052016_10-20", "052016_50-60", "052016_80-90", "062018_0-10",
"062018_10-30", "062018_30-45", "062018_45-60", "062018_60-80", "052021_0-10", 
"052021_10-30", "052021_30-50", "052016_control", "062018_control", "052021_control")
new_names = c("treatment_062014_10-20", "treatment_052016_10-20", "treatment_052016_50-60", "treatment_052016_80-90", "treatment_062018_0-10",
"treatment_062018_10-30", "treatment_062018_30-45", "treatment_062018_45-60", "treatment_062018_60-80", "treatment_052021_0-10", 
"treatment_052021_10-30", "treatment_052021_30-50", "depth_052016_control", "depth_062018_control", "depth_052021_control")
col2rename <- setNames(old_names, new_names)

# genomeabundance_lme_results_wtraits = genomeabundance_lme_results %>%
#   dplyr::left_join(mags_microtrait_matrixatgranularity3, by = c("genome" = "id")) %>%
#   dplyr::rename(any_of(col2rename))
genomeabundance_lme_results_wtraits = genomeabundance_lme_results %>%
  dplyr::select(-taxonomy_cols) %>%
  dplyr::left_join(bins2traitshmm_megamatrix, by = c("genome" = "id")) %>%
  dplyr::rename(any_of(col2rename))

genomeabundance_lme_results_wtraits_df = genomeabundance_lme_results_wtraits %>% as.data.frame()
# original data: Phy_and_Targeted
#                                     Bin         Phylum    Depth    TvC20
#1 14_1009_12_40cm_Thaumarchaeota_8705_38_5 Thaumarchaeota Increase Decrease
#2 14_0903_16_40cm_Thaumarchaeota_5674_38_9 Thaumarchaeota Increase  Neither
#     TvC40 cynS nit URE amiF mauAB qhpA amo_pmo hao nxrAB narGH napA narB nasA
#1 Decrease    0   1   0    0     0    0       1   0     0     0    0    0    0
#2 Decrease    0   1   0    0     0    0

# cols selected are: depth increase/decrease, followed by trait presence/absence

#############
####
#############
### 1
### Build Table for Phylum Testing
### removeZero removes functions/phyla that show zero frequency in the increased and decreased sets
build.phy.table <- function(data, comparison, removeZero = T) {
  result = data %>% 
    dplyr::mutate(lineage = case_when(lineage == "" ~ "NA",
                                      .default = lineage)) %>%
    dplyr::group_by(lineage) %>% 
    dplyr::count(across(comparison)) %>%
    tidyr::pivot_wider(names_from = c(comparison), values_from = n, values_fill = 0) %>%
    dplyr::mutate(total_inminus = sum(.[["-"]]), # column sum
                  total_inplus = sum(.[["+"]]),
                  total_inNS = sum(.[["NS"]]),
                  total = rowSums(across(c("-", "+", "NS")))) %>%
    dplyr::ungroup()
  if(removeZero == T) {
    result = result %>%
      dplyr::filter(`+` + `-` != 0)
  }
  result
    #data = genomeabundance_lme_results_wtraits %>% dplyr::select(taxa_level, comparison) %>% as.data.frame()
    #colnames(data)[1] = "lineage"
  # data is 2-column data frame, lineage and response status (NS, +, -)
    # response status column name should match "factor"
    #    lineage depth
    # 1 Actinobacteriota    NS
    # 2   Dormibacterota    NS
   #factor = comparison
   #tmp_phy_totals1 <- data1 %>% table() %>% as.data.frame()
   #as.data.frame(table(data))
  
   #tmp_phy_totals <- as.data.frame(table(data))
   #tmp_phy_totals <- reshape::cast(tmp_phy_totals, formula(paste0("lineage"," ~ ", factor)))
   #tmp_phy_totals <- data.frame(tmp_phy_totals, 
   #                             In_Dec = sum(tmp_phy_totals[, "-"]),
   #                             In_Inc = sum(tmp_phy_totals[, "+"]),
   #                             In_Nei = sum(tmp_phy_totals[, "NS"]),
   #                             Total = apply(tmp_phy_totals, 1, sum),
   #                             check.names=F)
   #if (removeZero == T){
   #  test_zero <- tmp_phy_totals[,c("-","+")] # Test and Remove rows where Depth and Treatment Both have Zero
   #  test_zero <- which(rowSums(test_zero) == 0) # Test and Remove rows where Depth and Treatment Both have Zero
   #  
   #  if (length(test_zero) == 0){
   #    tmp_phy_totals <- tmp_phy_totals
   #  } else{
   #    tmp_phy_totals <- tmp_phy_totals[-test_zero,] # Test and Remove rows where Depth and Treatment Both have Zero
   #  }   
   #}
   #tmp_phy_totals
}

### 2
### Build Table for Targeted Function Testing
### removeZero removes functions/phyla that show zero frequency in the increased and decreased sets
build.targ.table <- function(data, comparison, traits, total_inminus, total_inplus, total_inNS, removeZero = T) {
  result = data %>%
    # sum traits over increase/decrease/NS categories
    dplyr::group_by(across(comparison)) %>%
    dplyr::summarise(across(traits, sum)) %>%
    # turn around to yield traix X increase/decrease/NS counts matrix
    tidyr::pivot_longer(!comparison, names_to = "trait") %>%
    tidyr::pivot_wider(names_from = c(comparison), values_from = value) %>%
    dplyr::mutate(total_inminus = total_inminus, 
                  total_inplus = total_inplus,
                  total_inNS = total_inNS,
                  total = rowSums(across(c("-", "+", "NS")))) %>%
    dplyr::ungroup()
  # trait  +_count  -_count  NS_count  total_inminus  total_inplus total_inplus  total_inNS  total_categories
  if(removeZero == T) {
    result = result %>%
      dplyr::filter(`+` + `-` != 0)
  }
  result

  #data = genomeabundance_lme_results_wtraits %>% dplyr::select(comparison, binary_traits) %>% as.data.frame()
  #colnames(data)[1] = c("depth")
  #factor = "depth"
  ## data is data frame, first column response status (name should match factor), followed by trait columns
  ##    depth trait1 trait 2
  ## 1     NS
  ## 2     NS 
  #tmp_targ_totals <- aggregate(formula(paste0("."," ~ ", factor)), data, sum)
  #decrease_row = which(tmp_targ_totals[, factor] == "-")
  #increase_row = which(tmp_targ_totals[, factor] == "+")
  #neither_row = which(tmp_targ_totals[, factor] == "NS")
  #tmp_targ_totals <- tmp_targ_totals[,-1]
  #tmp_targ_totals <- t(tmp_targ_totals)
  #tmp_targ_totals <- as.data.frame(tmp_targ_totals)
  #tmp_targ_totals <- data.frame(trait = rownames(tmp_targ_totals),
  #                              Decrease = tmp_targ_totals[, decrease_row],
  #                              Increase = tmp_targ_totals[, increase_row],
  #                              Neither = tmp_targ_totals[, neither_row],
  #                              In_Dec = tmp_phy_totals[1, "In_Dec"],
  #                              In_Inc = tmp_phy_totals[1, "In_Inc"],
  #                              In_Nei = tmp_phy_totals[1, "In_Nei"],
  #                              Total = apply(tmp_targ_totals, 1, sum))
  #rownames(tmp_targ_totals) <- NULL
  #
  #if (removeZero == T){
  #  test_zero <- tmp_targ_totals[,c(2,3)] # Test and Remove rows where Depth and Treatment Both have Zero
  #  test_zero <- which(rowSums(test_zero) == 0) # Test and Remove rows where Depth and Treatment Both have Zero
  #  
  #  if (length(test_zero) == 0){
  #    tmp_targ_totals <- tmp_targ_totals
  #  } else{
  #    tmp_targ_totals <- tmp_targ_totals[-test_zero,] # Test and Remove rows where Depth and Treatment Both have Zero
  #  }   
  #}
  #tmp_targ_totals
}

### 3
### Run Fisher Test with Post Hoc Hypergeometric Enrichment Test
test.fish <- function(data){
  # conversion to data frame needed otherwise fisher matrix format gives
  # "all entries of 'x' must be nonnegative and finite" in fisher.text
  test_table <- data %>% as.data.frame()
  test_table_out <- data.frame(test_table, 
                               Fish_All_p = NA, 
                               Log2_OR = NA,
                               check.names = F)
  for (i in 1:nrow(test_table)){
    cat("Running test.fish for", test_table[i, 1], "\n")
    fish2x3_dat = c(test_table[i, "-"],
                      test_table[i, "+"],
                      test_table[i, "NS"],
                      test_table[i, "total_inminus"] - test_table[i, "-"],
                      test_table[i, "total_inplus"] - test_table[i, "+"],
                      test_table[i, "total_inNS"] - test_table[i, "NS"])
    fish2x2_dat = c(test_table[i, "-"],
                    test_table[i, "+"],
                    test_table[i, "total_inminus"] - test_table[i, "-"],
                    test_table[i, "total_inplus"] - test_table[i, "+"])
    fish2x3_dat <- matrix(fish2x3_dat, nrow = 2, ncol = 3, byrow = T,
                        dimnames = list(c("Yes", "No"), c("-", "+", "NS")))
    fish2x2_dat <- matrix(fish2x2_dat, nrow = 2, ncol = 2, byrow = T,
                        dimnames = list(c("Yes", "No"), c("-", "+")))
    
    tmp_test_all <- fisher.test(fish2x3_dat,
                              alternative="two.sided")
    tmp_test_pair <- fisher.test(fish2x2_dat,
                               alternative="two.sided")
    test_table_out[i, "Fish_All_p"] <- tmp_test_all$p.value
    test_table_out[i, "Log2_OR"] <- log2(tmp_test_pair$estimate)
  }
  test_table_out <- data.frame(test_table_out,
                               Fish_All_FDR = p.adjust(test_table_out[, "Fish_All_p"], method = "fdr"),
                               check.names = F)
  test_table_out
}

### 4
### Identify Comparisons for Permutation Test after Fischer Test and Run perm.test
perm.post.hoc <- function(fishertest_table, data, group, Fish_All_FDR_threshold, nrep = 1000, type = c("binary", "category")){
  # fishertest_table = Depth_Targeted_Out for binary
  # tab = Depth_Phy_Out for category
  # dat = Phy_and_Targeted in diamond
  # dat = genomeabundance_lme_results_wtraits_df
  # group = "depth_052016_control"
  fishertest_table = fishertest_table %>%
    dplyr::rename(trait_or_lineage = names(.)[1])

  perm_out = fishertest_table %>% tibble::as_tibble() %>%
    dplyr::filter(Fish_All_FDR <= Fish_All_FDR_threshold) %>%
    dplyr::mutate(abs_diff = NA, perm_p = NA) %>%
    dplyr::select(trait_or_lineage, abs_diff, perm_p)
  cat("Number of comparisons passing threshold: ", nrow(perm_out), "\n")

  if(type == "binary"){
    for(i in 1:nrow(perm_out)){
      #cat("Running perm.post.hoc for ", perm_out %>% slice(i),  "\n")
      perm_test_tmp <- perm.test(trait_or_lineage = perm_out %>% slice(i) %>% pull(trait_or_lineage),
                                 group = group,
                                 data = data,
                                 nrep = nrep,
                                 type  = type)
      
      perm_out[i,2] <- perm_test_tmp[["group_hit_diff"]]
      perm_out[i,3] <- perm_test_tmp[["p_val"]]
      print(paste0("Completed Testing For: ",perm_out[i, 1]))
    }
    perm_out = perm_out %>%
      dplyr::mutate(perm_fdr = p.adjust(perm_p))    
    merge_fac <- colnames(perm_out)[1]
    main_out = fishertest_table %>%
      dplyr::left_join(perm_out, by = c("trait_or_lineage" = "trait_or_lineage"))
  }
  
  if(type == "category"){
    
    category_col_name <- colnames(perm_out)[1]
    for(i in 1:nrow(perm_out)){
      
      # cat_test is the actual taxa name
      perm_test_tmp <- perm.test(trait_or_lineage = category_col_name,
                                 group = group,
                                 data = data,
                                 nrep = nrep,
                                 type  = type,
                                 cat_test = perm_out %>% slice(i) %>% pull(trait_or_lineage))
      
      perm_out[i,"abs_diff"] <- perm_test_tmp[["group_hit_diff"]]
      perm_out[i,"perm_p"] <- perm_test_tmp[["p_val"]]
      print(paste0("Completed Testing For: ",perm_out[i,1]))
    }
    
    perm_out = perm_out %>%
      dplyr::mutate(perm_fdr = p.adjust(perm_p))    
    merge_fac <- colnames(perm_out)[1]
    main_out = fishertest_table %>%
      dplyr::left_join(perm_out, by = c("trait_or_lineage" = "trait_or_lineage"))
  }
  
  main_out
}

### 5
### Run Permutation test on selected function or Category
perm.test <- function(trait_or_lineage, group, data, nrep = 1000, type = c("binary", "category"), cat_test){

  # x is gene_name in Diamond or category_col_name (for instance Phylum)
  # x: trait name or category_col_name (for instance lineage)
  # trait_or_lineage = as.character(perm_out[i, 1])
  # group: Depth (treatment) in Diamond
  # group = "depth_052016_control"
  # dat: all the dataset
  # data = genomeabundance_lme_results_wtraits
  ## Perform Testing for Binary Variable in Column
  if(type == "binary"){
  
    # Create List to hold output
    out_list <- list()
  
    # Parse Grouping and Functional Data Desired
    func_dat = data %>%
      dplyr::select(trait_or_lineage, group)
    out_list[["func_dat"]] <- func_dat %>% as.data.frame()

    # Determine Native Counts and Groupings 
    sample_dist <- table(func_dat)
    group1 <- rownames(sample_dist)[1]
    group1_tot <- sample_dist[1,1] + sample_dist[1,2]
    group2 <- rownames(sample_dist)[2]
    group2_tot <- sample_dist[2,1] + sample_dist[2,2]

    # Calculate Original Fractional Difference for factor being tested
    group_hit_diff <- abs((sample_dist[1,2]/group1_tot) - (sample_dist[2,2]/group2_tot))
    grouping_vec <- c(rep(group1, group1_tot), rep(group2, group2_tot))
   
     # Perform Random Sampling and Group Assignment
    perm_res <- data.frame(Iteration = 1:nrep, Diff = 1:nrep)
   
    for(i in 1:nrep){
      # cat(i, "\n")
      perm_dat <- sample(func_dat %>% pull(trait_or_lineage),
                         size = length(grouping_vec),
                         replace = F)
      
      # deal with permutation that selects all zeros for function count
      if(sum(perm_dat) == 0){
        perm_res[i,2] <- 0
        next
      }
      
      group_dat <- sample(grouping_vec,
                          size = length(grouping_vec),
                          replace = F)
      test_dat <- data.frame(group = group_dat,
                             x = perm_dat)
      test_tab <- table(test_dat)
      
      # Calculate Test Statistic
      # UK- deal with permutation with zero counts
      if((dim(test_tab)[2] == 1) | (dim(test_tab)[1] == 1)) {
        next
      } else {
        test_hit_diff <- ((test_tab[1,2]/group1_tot) - (test_tab[2,2]/group2_tot))
      }
      # add permuted difference data to perm_res table
      perm_res[i,2] <- abs(test_hit_diff)
    }

    # Calculate p-value
    above_obs <- sum(perm_res$Diff >= group_hit_diff)
    p_val <- above_obs/nrep
    
    # Store All Data in Output List
    out_list[["group_hit_diff"]] <- group_hit_diff
    out_list[["perm_res"]] <- perm_res
    out_list[["above_obs"]] <- above_obs
    out_list[["p_val"]] <- p_val
  }

  
  ## Perform Testing for Categorical Variable in Column
  if(type == "category"){
    
    # Create List to hold output
    out_list <- list()
    
    # Parse Grouping and Functional Data Desired
    func_dat = data %>%
      dplyr::select(lineage, group) %>%
      # make sure empty is renamed
      dplyr::mutate(lineage = case_when(lineage == "" ~ "NA",
                                      .default = lineage)) %>%
      dplyr::filter(lineage != "") %>% 
      dplyr::rename(trait = lineage,
                    group = group)
    out_list[["func_dat"]] <- func_dat

    # Determine Native Counts and Groupings
    # sample_dist <- table(func_dat)
    sample_dist = func_dat %>%
      dplyr::group_by(trait) %>% 
      dplyr::count(across(group)) %>%
      tidyr::pivot_wider(names_from = c(trait), values_from = n, values_fill = 0) %>% 
      column_to_rownames(var = "group")
   
    group1 <- rownames(sample_dist)[1]
    group1_tot <- unname(rowSums(sample_dist)[1])
    group2 <- rownames(sample_dist)[2]
    group2_tot <- unname(rowSums(sample_dist)[2])
    
    group1_x_count <- sample_dist[group1, which(colnames(sample_dist) == cat_test)]
    group2_x_count <- sample_dist[group2, which(colnames(sample_dist) == cat_test)]
    
    # Calculate Original Fractional Difference for factor being tested
    group_hit_diff <- abs((group1_x_count/group1_tot) - (group2_x_count/group2_tot))
    
    grouping_vec <- c(rep(group1, group1_tot), rep(group2, group2_tot))

    # Perform Random Sampling and Group Assignment
    perm_res <- data.frame(Iteration = 1:nrep, Diff = 1:nrep)
  
    for(i in 1:nrep) {
      perm_dat <- sample(func_dat %>% pull(trait),
                         size = length(grouping_vec),
                         replace = F)
      perm_dat <- ifelse(perm_dat == cat_test,1,0)

    # deal with permutation that selects all zeros for function count
      if(sum(perm_dat) == 0){
        perm_res[i,2] <- 0
        next
      }
    
      group_dat <- sample(grouping_vec,
                          size = length(grouping_vec),
                          replace = F)
      test_dat <- data.frame(group = group_dat,
                             x = perm_dat)
      test_tab <- table(test_dat)
      
      # Calculate Test Statistic
      test_hit_diff <- abs((test_tab[1,2]/group1_tot) - (test_tab[2,2]/group2_tot))
    
    # add permuted difference data to perm_res table
      perm_res[i,2] <- test_hit_diff
    }
    
    # Calculate p-value
    above_obs <- sum(perm_res$Diff >= group_hit_diff)
    p_val <- above_obs/nrep
    
    # Store All Data in Output List
    out_list[["group_hit_diff"]] <- group_hit_diff
    out_list[["perm_res"]] <- perm_res
    out_list[["above_obs"]] <- above_obs
    out_list[["p_val"]] <- p_val
  }
  
  out_list 
}
#############
####
#############

#######
### Analyze Depth Gradient
#######
taxa_level = "phylum"
# treatment effect using 10-20 interval from year 052016

all_comparisons = c("treatment_062014_10-20", "treatment_052016_10-20", "treatment_052016_50-60", "treatment_052016_80-90",
"treatment_062018_0-10", "treatment_062018_10-30", "treatment_062018_30-45", "treatment_062018_45-60", "treatment_062018_60-80",
"treatment_052021_0-10", "treatment_052021_10-30", "treatment_052021_30-50")

significant_traits_list = list()
for(c in 1:length(all_comparisons)) {
  cat("Running for comparison:", all_comparisons[c], "\n")
  comparison = all_comparisons[c]
  #traits = binary_traits
  traits = select_traits
  # prep a data frame of the whole data removing taxonomy columns not being tested and naming the one tested as "lineage"
  # turn empty lineage to "NA"
  genomeabundance_lme_results_wtraits_temp  = genomeabundance_lme_results_wtraits %>%
    dplyr::select(-setdiff(taxonomy_cols, taxa_level)) %>%
    dplyr::rename(lineage = taxa_level) %>%
    dplyr::mutate(lineage = case_when(lineage == "" ~ "NA",
                                        .default = lineage))
  
  data = genomeabundance_lme_results_wtraits %>% dplyr::select(taxa_level, comparison) %>% dplyr::rename(lineage = taxa_level)
  tmp_phy_totals <- build.phy.table(data, comparison, removeZero = T)
  
  data = genomeabundance_lme_results_wtraits %>% dplyr::select(comparison, traits)
  total_inminus = tmp_phy_totals %>% pull(total_inminus) %>% unique()
  total_inplus = tmp_phy_totals %>% pull(total_inplus) %>% unique()
  total_inNS = tmp_phy_totals %>% pull(total_inNS) %>% unique()
  # this table will have rows if there is any genomes with the trait in + or - genomes
  tmp_targ_totals <- build.targ.table(data, comparison, traits, total_inminus, total_inplus, total_inNS, removeZero = T) 
  
  # Run Primary Fischer Testing
  Depth_Targeted_Out <- test.fish(tmp_targ_totals)
  Depth_Phy_Out <- test.fish(tmp_phy_totals)
  
  # Run Post-Hoc Permutation Testing
  # type=binary because traits
  set.seed(1234)
  Depth_Targeted_Out <- perm.post.hoc(fishertest_table = Depth_Targeted_Out,
                                      data = genomeabundance_lme_results_wtraits_temp,
                                      group = comparison,
                                      nrep = 10000,
                                      Fish_All_FDR_threshold = 0.15,
                                      type = "binary")
  
  
  #set.seed(1234)
  #Depth_Phy_Out <- perm.post.hoc(fishertest_table = Depth_Phy_Out,
  #                               data = genomeabundance_lme_results_wtraits_temp,
  #                               group = comparison,
  #                               nrep = 10000,
  #                               Fish_All_FDR_threshold = 0.2,
  #                               type = "category")
  ######
  ###  Up Down Plots
  ######
  all_lineages = genomeabundance_lme_results_wtraits_temp %>% pull(lineage) %>% sort() %>% unique()
  lineage_colors = read_colorpalette()[1:length(all_lineages)]
  names(lineage_colors) = all_lineages
  
  # Subset Data for Significant Functions with Depth
  FDR = 0.1
  significant_traits = Depth_Targeted_Out %>% tibble::as_tibble() %>% dplyr::filter(Fish_All_FDR < FDR) %>% dplyr::pull(trait_or_lineage)
  significant_traits_list[[c]] = cbind(comparison, significant_traits)
}

## restrict to significant
depth_figure = genomeabundance_lme_results_wtraits_temp %>%
  dplyr::select(lineage, comparison, traits) %>%
  dplyr::filter(across(comparison) == "-" | across(comparison) == "+") %>%
  # remove bin column and other comparison columns not of interest
  #dplyr::select(!c("genome", setdiff(new_names, comparison), setdiff(taxonomy_cols, taxa_level)))
  dplyr::group_by(lineage, across(comparison)) %>%
  dplyr::summarise(across(traits, sum),.groups = 'drop') %>%
  tidyr::pivot_longer(!c("lineage", comparison), names_to = "trait") %>%
  dplyr::filter(trait %in% significant_traits)

depth_figure_plus = depth_figure %>% dplyr::filter(across(comparison) == "+")
depth_figure_minus = depth_figure %>% dplyr::filter(across(comparison) == "-")

ggplot() +
  geom_bar(data = depth_figure_minus, aes(x = trait, y = value, fill = lineage),
           stat = "identity", color = "black", width = 0.8, size = 0.3) +
  geom_bar(data = depth_figure_plus, aes(x = trait, y = -1*value, fill = lineage),
           stat = "identity", color = "black",width = 0.8, size = 0.3) +
  geom_hline(yintercept = 0, size = 0.8) +
  scale_fill_manual(values = lineage_colors) +
  xlab(NULL) +
  ylab(NULL) +
  theme(axis.text.x = element_text(angle=0, vjust=0.5, size = 6),
        axis.ticks.x = element_blank(),
        legend.position="none")

###########
# lineage enrichments
###########
taxa_level = "phylum"
# prep a data frame of the whole data removing taxonomy columns not being tested and naming the one tested as "lineage"
# turn empty lineage to "NA"
genomeabundance_lme_results_wtraits_temp  = genomeabundance_lme_results_wtraits %>%
  dplyr::select(-setdiff(taxonomy_cols, taxa_level)) %>%
  dplyr::rename(lineage = taxa_level) %>%
  dplyr::mutate(lineage = case_when(lineage == "" ~ "NA",
                                        .default = lineage))

all_comparisons = c("treatment_062014_10-20", "treatment_052016_10-20", "treatment_052016_50-60", "treatment_052016_80-90", 
  "treatment_062018_0-10", "treatment_062018_10-30", "treatment_062018_30-45", "treatment_062018_45-60", 
  "treatment_062018_60-80", "treatment_052021_0-10", "treatment_052021_10-30", "treatment_052021_30-50", 
  "depth_052016_control"  , "depth_062018_control", "depth_052021_control")
lineage_enrichments_list = list()
for(i in 1:length(all_comparisons)) {
  comparison = all_comparisons[i]
  cat(i, "\t", comparison, "\n")
  data = genomeabundance_lme_results_wtraits %>% 
    dplyr::select(taxa_level, comparison) %>%
    dplyr::rename(lineage = taxa_level)

  tmp_phy_totals <- build.phy.table(data, comparison, removeZero = T)
  # run primary fisher test
  Depth_Phy_Out <- test.fish(tmp_phy_totals)
  # Run Post-Hoc Permutation Testing
  set.seed(1234)
  Depth_Phy_Out <- perm.post.hoc(fishertest_table = Depth_Phy_Out,
                                 data = genomeabundance_lme_results_wtraits_temp,
                                 group = comparison,
                                 nrep = 10000,
                                 Fish_All_FDR_threshold = 0.1,
                                 type = "category")
  lineage_enrichments_list[[i]] = 
    cbind(comparison, 
          Depth_Phy_Out %>% tibble::as_tibble() %>% dplyr::filter(Fish_All_FDR < 0.05) %>% dplyr::select(trait_or_lineage, Fish_All_FDR)
     )
}
lineage_enrichments_list_all = do.call(bind_rows, lineage_enrichments_list) %>% tibble::as_tibble()
# up/down plots
# Subset Data for Significant Phyla with Depth
comparison = "depth_052021_control"
data = genomeabundance_lme_results_wtraits %>% dplyr::select(taxa_level, comparison) %>%dplyr::rename(lineage = taxa_level)
tmp_phy_totals <- build.phy.table(data, comparison, removeZero = T)
significant_phyla = lineage_enrichments_list_all %>%
  dplyr::filter(comparison == "depth_052021_control" & trait_or_lineage != "__") %>%
  dplyr::pull(trait_or_lineage)

Fig4A_Dat <- tmp_phy_totals[tmp_phy_totals$lineage %in% significant_phyla,]
#Fig4A_Dat <- data.frame(Fig4A_Dat, Diff = (Fig4A_Dat$Decrease/Fig4A_Dat$In_Dec) - (Fig4A_Dat$Increase/Fig4A_Dat$In_Inc))
Fig4A_Dat <- data.frame(Fig4A_Dat, Diff = (Fig4A_Dat$`-`/Fig4A_Dat$total_inminus) - (Fig4A_Dat$`+`/Fig4A_Dat$total_inplus), check.names = F)
Fig4A_Dat <- Fig4A_Dat[,c(1,9)]

ordering <- data.frame(Fig4A_Dat[order(Fig4A_Dat$Diff, decreasing = T),], rank = 1:length(significant_phyla))
ordering <- ordering[,-2]

lineage2color = getlineage2color(type = "marker")

lineage_colors = gsub(".*p__|;c", "", lineage2color%>%pull(color))
names(lineage_colors) = gsub(".*p__|;c", "", lineage2color%>%pull(lineage))

ggplot(Fig4A_Dat, aes(x = reorder(lineage, - Diff), y = Diff, fill = lineage)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = lineage_colors) +
  geom_hline(yintercept = 0, size = 0.5) +
  xlab(NULL) +
  ylab(NULL) +
  ylim(c(-0.3,0.3)) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank())




######## SCRATCH
# Produce Count Tables Based on Depth
# col2: phylum, col3: increase/decrease
data1 = genomeabundance_lme_results_wtraits %>% dplyr::select(taxa_level, comparison) %>% dplyr::rename(lineage = phylum)

data = genomeabundance_lme_results_wtraits %>% dplyr::select(taxa_level, comparison) %>% as.data.frame()
colnames(data)[1] = "lineage"
tmp_phy_totals <- build.phy.table(data, comparison, removeZero = T)

# cols selected are: depth increase/decrease, followed by trait presence/absence
data = genomeabundance_lme_results_wtraits %>% dplyr::select(comparison, binary_traits) %>% as.data.frame()
colnames(data)[1] = c("depth")
tmp_targ_totals <- build.targ.table(data, "depth", removeZero = T) 

# Run Primary Fischer Testing
Depth_Targeted_Out <- test.fish(tmp_targ_totals)
Depth_Phy_Out <- test.fish(tmp_phy_totals)

# Run Post-Hoc Permutation Testing
set.seed(1234)
Depth_Targeted_Out <- perm.post.hoc(tab = Depth_Targeted_Out,
                                    dat = genomeabundance_lme_results_wtraits_df,
                                    group = "depth_052016_control",
                                    nrep = 10000,
                                    type = "binary")

set.seed(1234)
Depth_Phy_Out <- perm.post.hoc(tab = Depth_Phy_Out,
                               dat = genomeabundance_lme_results_wtraits_df,
                               group = "depth_052016_control",
                               nrep = 10000,
                               type = "category")

###  Up Down Plots
all_lineages = sort(unique(genomeabundance_lme_results_wtraits_df[, "lineage"]))
lineage_colors = read_colorpalette()[1:length(all_lineages)]
names(lineage_colors) = all_lineages

# Subset Data for Significant Functions with Depth
FDR = 0.05
significant_traits = Depth_Targeted_Out %>% tibble::as_tibble() %>% dplyr::filter(Fish_All_FDR < FDR) %>% dplyr::pull(trait)

Depth_figure <- subset(genomeabundance_lme_results_wtraits_df,  get(comparison) == "-" |  get(comparison) == "+")
# remove bin column and other comparison columns not of interest
Depth_figure <- Depth_figure[, !colnames(Depth_figure) %in% c("genome", setdiff(new_names, comparison), setdiff(taxonomy_cols, taxa_level))]
colnames(Depth_figure)[which(colnames(Depth_figure) == taxa_level)] = "lineage"
Depth_figure <- aggregate(formula(paste0(".~ lineage + ", comparison)), data = Depth_figure, FUN = sum)
Depth_figure <- melt(Depth_figure)

Depth_figure <- Depth_figure[Depth_figure$variable %in% significant_traits,]

depth_inc <- subset(Depth_figure, get(comparison) == "+")
depth_dec <- subset(Depth_figure, get(comparison) == "-")

ggplot() +
  geom_bar(data = depth_dec, aes(x = variable, y = value, fill = lineage),
           stat = "identity", color = "black", width = 0.8, size = 0.3) +
  geom_bar(data = depth_inc, aes(x = variable, y = -1*value, fill = lineage),
           stat = "identity", color = "black",width = 0.8, size = 0.3) +
  geom_hline(yintercept = 0, size = 0.8) +
  scale_fill_manual(values = lineage_colors) +
  xlab(NULL) +
  ylab(NULL) +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position="none")




    Depth cynS nit URE amiF mauAB qhpA amo_pmo hao nxrAB narGH napA narB nasA
1 Increase    0   1   0    0     0    0       1   0     0     0    0    0    0
2 Increase    0   1   0    0     0    0       1   0     0     0    0    0    0
3 Increase    0   1   1    0     0    0       1   0     0     0    0    0    0
4 Increase    0   1   0    0     0    0       1   0     0     0    0    0    0
5 Increase    0   1   1    0     0    0       1   0     0     0    0    0    0
6  Neither    1   1   0    0     0    0       1   0     0     0    0    0    0
7 Increase    0   1   1    0     0    0       1   0     0     0    0    0    0

                Phylum Decrease Increase Neither In_Dec In_Inc In_Nei Total
1        Acidobacteria       25       75      38    179    391    223   138
2       Actinobacteria       19       21      22    179    391    223    62
3  Alphaproteobacteria       11       10       5    179    391    223    26
4                ANGP1        1        4       0    179    391    223     5
5        Bacteroidetes        0        0       5    179    391    223     5
6       Bathyarchaeota        0       19       6    179    391    223    25
7   Betaproteobacteria        8       22       7    179    391    223    37
8          Chloroflexi       45       68      46    179    391    223   159
9  Deltaproteobacteria        6       15      11    179    391    223    32
10       Euryarchaeota        0       21       5    179    391    223    26
11 Gammaproteobacteria       27        1       4    179    391    223    32
12    Gemmatimonadetes        3       30      12    179    391    223    45
13      Ignavibacteria        0        0       1    179    391    223     1
14         Nitrospirae        0       10       1    179    391    223    11
15            RIF-WS3X        0       10       1    179    391    223    11
16        Rokubacteria        2       26      12    179    391    223    40
17      Thaumarchaeota        0       15       5    179    391    223    20
18     Verrucomicrobia       32       44      42    179    391    223   118