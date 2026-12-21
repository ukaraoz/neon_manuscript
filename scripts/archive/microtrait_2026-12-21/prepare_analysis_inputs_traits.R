#########
### prepares several inputs for analysis from primary outputs 
#########
library(dplyr)
library(tibble)
library(tidyr)
library(stringr)
library(seqinr)
library(pheatmap)
library(ComplexHeatmap)
library(ggplot2)
library(microtrait)

base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript"
data_dir = file.path(base, "data")
source(file.path(base, "scripts/misc.R"))
source(file.path(base, "scripts/neon_microtrait_utils.R"))
#results_dir = file.path(base, "results")
out_dir = data_dir

microtrait_finalselectcolumns = read.table(file.path(base, "data/microtrait-finalselectcolumns.txt"), header = F, check.names = F, sep = "\t")[,1]

taxonomy_file = file.path(base, "data/gtdbtk.ar53bac120.summary.tsv")
taxonomy = read_gtdbtaxonomy(taxonomy_file)$taxonomy
taxonomy_cols = colnames(taxonomy)[-1]

# create annotation megamatrix: microtrait + microtrait hmms + additional hmms + additional traits
# last two are outputs from hmmhits2traits.R
count_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "count") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
binary_traits = traits_listbygranularity[[3]] %>% dplyr::filter(`microtrait_trait-type` == "binary") %>% dplyr::filter(`microtrait_trait-name` != "Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation") %>% dplyr::pull(`microtrait_trait-name`) %>% as.character()
# read microtrait output and update for amopmobytaxonomy
mags_microtrait_hmm_matrix.file = file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/hmm_matrix.txt")
mags_microtrait_rule_matrix.file = file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/rule_matrix.txt")
mags_microtrait_matrixatgranularity3.file = file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly/trait_matrixatgranularity3.txt")
# read MAG trait data
mags_microtrait_hmm_matrix = read.table(mags_microtrait_hmm_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_rule_matrix = read.table(mags_microtrait_rule_matrix.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()
mags_microtrait_matrixatgranularity3 = read.table(mags_microtrait_matrixatgranularity3.file, header = T, check.names = F, sep = "\t") %>% tibble::as_tibble()

bins2additionaltraits.file = file.path(data_dir, "additional_hmms/bins2additionaltraits.txt")
bins2additionaltraits = read.table(bins2additionaltraits.file, header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()

bins2traitshmm_megamatrix = mags_microtrait_matrixatgranularity3 %>%
  dplyr::left_join(bins2additionaltraits, by = c("id" = "id")) %>%
  dplyr::left_join(mags_microtrait_hmm_matrix, by = c("id" = "id")) %>%
  dplyr::left_join(mags_microtrait_rule_matrix, by = c("id" = "id"))

# Start building the trait matrix
# First bring in the manually curated amo/pmo
bin2amopmo = read.table(file.path(base, "data/bin2amopmo.txt"), header = T, check.names = F, sep = "\t") %>% tibble::as_tibble() %>%
  dplyr::select(c("id", "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway"))
bins2traitshmm_megamatrix = bins2traitshmm_megamatrix %>%
  # REMOVE original assignment from microtrait first
  dplyr::select(-c("Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
                  "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway")) %>%
  dplyr::left_join(bin2amopmo, by = c("id" = "id"))


# add taxonomy
bins2traits_final_temp = bins2traitshmm_megamatrix %>%
  dplyr::left_join(taxonomy, by = c("id" = "user_genome")) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:Calvin Cycle`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:Calvin Cycle` = 
                                       case_when(((`prk` == 1) |
                                                  (`rbcS` == 1) |
                                                  (`rbcL` == 1) |
                                                  (`Carbon_fixation__Form_I__rubisco_form_I` == 1) |
                                                  (`Carbon_fixation__Form_II__rubisco_form_II` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate pathway` = 
                                       case_when(((`mcr` == 1) |
                                                  (`asd1` == 1) |
                                                  (`acr` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate/4-hydroxybutyrate pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:3-hydroxypropionate/4-hydroxybutyrate pathway` = 
                                       case_when(((`4hbl1` == 1) |
                                                  (`4hbl2` == 1) |
                                                  (`4hbl3` == 1) |
                                                  (`Carbon_fixation__4hbl_arch__K18593` == 1) |
                                                  (`pcc1` == 1) |
                                                  (`pcc2` == 1) |
                                                  (`pcc3` == 1) |
                                                  (`pcc4` == 1) |
                                                  (`pcc5` == 1) |
                                                  (`pcc6` == 1) |
                                                  (`abfD` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:dicarboxylate-hydroxybutyrate pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:dicarboxylate-hydroxybutyrate pathway` = 
                                       case_when(((`4hbl1` == 1) |
                                                  (`4hbl2` == 1) |
                                                  (`4hbl3` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive acetyl-CoA pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive acetyl-CoA pathway` = 
                                       case_when(((`cooS` == 1) |
                                                  (`acsB` == 1) |
                                                  (`cdhA` == 1) |
                                                  (`cdhB` == 1) |
                                                  (`cdhC` == 1) |
                                                  (`acsC` == 1) |
                                                  (`acsD` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive citric acid pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:reductive citric acid pathway` = 
                                       case_when(((`aclA` == 1) |
                                                  (`aclB` == 1) |
                                                  ((`oforA` == 1) &
                                                   (`oforB` == 1) &
                                                   (`oforC` == 1) &
                                                   (`oforD` == 1)) |
                                                  (`porA` == 1) |
                                                  (`porB` == 1) |
                                                  (`porD` == 1) |
                                                  (`porG` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:carboxysome`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:carboxysome` = 
                                       case_when(((`ccmK` == 1) |
                                                  (`ccmL` == 1) |
                                                  (`ccmM` == 1) |
                                                  (`ccmN` == 1) |
                                                  (`ccmO` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  #########
  # rename pmo as aerobic methane oxidation pathway
  dplyr::rename(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:aerobic methane oxidation pathway` = 
    `Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway`) %>%
  # soluble methane monooxygenase (sMMO, mmoXYZCD). This column was previously named "anaerobic methane oxidation
  # pathway", which was wrong: sMMO is an AEROBIC (O2-dependent) enzyme, like pMMO. Anaerobic methane oxidation
  # (ANME reverse methanogenesis via mcr; NC10 intra-aerobic) is not captured by these genes. Renamed 2026-11-15.
  # Note: mmoX-like hits also come from related soluble di-iron monooxygenases that act on other substrates, so this
  # column alone does not indicate methanotrophy (in dRep winners it hits Methylophilaceae, Rhodocyclaceae, ...).
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:soluble methane monooxygenase (sMMO)` =
                                       case_when(((`mmoX` == 1) |
                                                  (`mmoY` == 1) |
                                                  (`mmoZ` == 1) |
                                                  (`mmoC` == 1) |
                                                  (`mmoD` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methanol oxidation pathway calcium` = 
                                       case_when(((`C1_metabolism__mxaF__mxaF_v2` == 1) |
                                                  (`mxaJ` == 1) |
                                                  (`mxaG` == 1) |
                                                  (`mxaI` == 1) |
                                                  (`mxaA` == 1) |
                                                  (`mxaC` == 1) |
                                                  (`mxaD` == 1) |
                                                  (`mxaK` == 1) |
                                                  (`mxaL` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methanol oxidation pathway lanthanide` = 
                                       case_when((`C1_metabolism__xoxF_v2` == 1) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:H4F pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:H4F pathway` = 
                                       case_when((`fchA` == 1) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:PHB cycle`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:PHB cycle` = 
                                       case_when(((`phbC` == 1) |
                                                  (`phaZ` == 1) |
                                                  (`phaZ2` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with serine pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with serine pathway` = 
                                       case_when(((`glyA` == 1) |
                                                  (`agxt` == 1) |
                                                  (`hprA` == 1) |
                                                  (`mtkB` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with RuMP pathway`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde assimilation with RuMP pathway` = 
                                       case_when(((`hxlA` == 1) |
                                                  (`hps-phi` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:N compounds:assimilatory nitrate reduction`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:N compounds:assimilatory nitrate reduction` = 
                                       case_when(((`nasA` == 1) |
                                                  (`nasB` == 1) |
                                                  (`narB` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation` = 
                                       case_when(((`nifD` == 1) |
                                                  (`nifK` == 1) |
                                                  (`nifH` == 1) |
                                                  (`anfG` == 1) |
                                                  (`vnfD` == 1) |
                                                  (`vnfG` == 1) |
                                                  (`vnfK` == 1) |
                                                  (`vnfH` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to aspartate`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to aspartate` = 
                                       case_when(((`aspB` == 1) |
                                                  (`aspC` == 1) |
                                                  (`yhdR` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamate`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamate` = 
                                       case_when(((`gudB` == 1) |
                                                  (`gdh2` == 1) |
                                                  (`gdhA_1` == 1) |
                                                  (`gdhA_2` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamine`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamine` = 
                                       case_when((`glnA` == 1) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Acquisition:Substrate assimilation:S compounds:assimilatory sulfate reduction`) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:S compounds:assimilatory sulfate reduction` = 
                                       case_when(((`cysI` == 1) |
                                                  (`cysJ` == 1) |
                                                  (`sir` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:glyoxylate cycle`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:glyoxylate cycle` = 
                                       case_when((`aceA` == 1) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:TCA cycle`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:TCA cycle` = 
                                       case_when(((`pdhD` == 1) |
                                                  (`ogdh` == 1) |
                                                  (`dlst` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex I`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex I` = 
      case_when(((`nuoA` == 1) | (`nuoB` == 1) | (`nuoC` == 1) | (`nuoD` == 1) | (`nuoE` == 1) |
                 (`nuoF` == 1) | (`nuoG` == 1) | (`nuoH` == 1) | (`nuoI` == 1) | (`nuoJ` == 1) |
                 (`nuoK` == 1) | (`nuoL` == 1) | (`nuoM` == 1) | (`nuoN` == 1)) ~ 1,
        TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex II`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex II` = 
      case_when(((`sdhA` == 1) | (`sdhB` == 1) | (`sdhC` == 1) |
                 (`frdA` == 1) |  (`frdB` == 1) | (`frdC` == 1)) ~ 1,
        TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex III`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex III` = 
      case_when(((`qcrA` == 1) | (`fbcH` == 1) | (`petB_2` == 1) |
                 (`petB_1` == 1) | (`qcrB` == 1)) ~ 1,
        TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex IV`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex IV` = 
      case_when(((`cyoA` == 1) | (`cyoB` == 1) | (`cyoC` == 1) |
                 (`coxA` == 1) | (`coxB` == 1) |  (`coxC` == 1) |
                 (`qoxA` == 1) | (`qoxB` == 1) | (`qoxC` == 1) |
                 (`ccoN` == 1) | (`ccoO` == 1) | (`ccoP` == 1)) ~ 1,
                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemoorganoheterotrophy:anaerobic respiration:DNRA` = 
      case_when(((`Nitrogen_cycling__nrfA__K03385` == 1) |
                 (`Nitrogen_cycling__nrfH__K15876` == 1)) ~ 1,
                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification nitrate to nitrite` = 
      case_when(((`narG` == 1) | (`narH` == 1) | (`narI_dsrM` == 1) |
                 (`napA` == 1) | (`napB` == 1)) ~ 1,
                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification nitrite to nitric oxide` = 
      case_when(((`nirS` == 1) | (`nirK` == 1)) ~ 1,
                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification nitric oxide to nitrous oxide` = 
      case_when(((`norB` == 1) | (`norC` == 1)) ~ 1,
                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification nitrous oxide to nitrogen` = 
      case_when((`nosZ` == 1) ~ 1,
                TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfur`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfur` = 
                                       case_when(((`sreA` == 1) |
                                                  (`sreB` == 1) |
                                                  (`sreC` == 1) |
                                                  (`hydG` == 1) |
                                                  (`hydB_4` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfate`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfate` = 
                                       case_when(((`aprA` == 1) |
                                                  (`aprB` == 1) |
                                                  (`sat` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfite`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfite` = 
                                       case_when(((`dsrA` == 1) |
                                                  (`dsrB` == 1) |
                                                  (`asrA` == 1) |
                                                  (`asrB` == 1) |
                                                  (`asrC` == 1) |
                                                  (`mccA` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSO`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSO` = 
                                       case_when(((`dmsA` == 1) |
                                                  (`dmsB` == 1) |
                                                  (`dmsC` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSP`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSP` = 
                                       case_when((`dddL` == 1) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:thiosulfate`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:thiosulfate` = 
                                       case_when(((`phsA` == 1) |
                                                  (`phsB` == 1) |
                                                  (`phsC` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:tetrathionate`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:tetrathionate` = 
                                       case_when(((`ttrA` == 1) |
                                                  (`ttrB_dsrO` == 1) |
                                                  (`ttrC` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
#  this is Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:Fe as terminal electron acceptor:ferric ion`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:Fe as terminal electron acceptor:ferric ion` = 
        case_when(((`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:mtrCAB` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcF` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcS` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcZ` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:DFE_operons` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:FmnA` == 1)) ~ 1,
              TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:As as terminal electron acceptor:arsenate`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:As as terminal electron acceptor:arsenate` = 
                                       case_when((`As_cycling__arrA__arrA` == 1) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:Se as terminal electron acceptor:selenate`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:Se as terminal electron acceptor:selenate` = 
      case_when(((`Selenate_reduction__YgfK__K12527` == 1) |
                 (`Selenate_reduction__xdhD__K12528` == 1) |
                 (`Selenate_reduction__ygfM__K12529` == 1) |
                 (`serA` == 1) |
                 (`serB` == 1) |
                 (`serC` == 1)) ~ 1,
                TRUE ~0)) %>%
dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` = 
                                       case_when(((`mcrA` == 1) |
                                                  (`mcrB` == 1) |
                                                  (`mcrC` == 1) |
                                                  (`mcr2` == 1) |
                                                  (`mcrG` == 1) |
                                                  (`mcrD` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis` = 
        case_when((((`fwdA` == 1) | (`fwdB` == 1) | (`fwdC` == 1) | (`fwdD` == 1) |
                    (`fwdF` == 1) | (`fwdH` == 1) | (`fwdG` == 1) | (`fwdE` == 1) | 
                    (`ftr` == 1) | (`mtdch` == 1) | (`hmd` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis` = 
        case_when((((`cdhC` == 1) | (`acsC` == 1) | (`acsD` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanethiol`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanethiol` = 
        case_when((((`mmtsA` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanol`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanol` = 
        case_when((((`mtaB` == 1) | (`mtaC` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from TMAO`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from TMAO` = 
        case_when((((`torA` == 1) | (`torZ` == 1) | (`torC` == 1) | (`torY` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from monomethylamine`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from monomethylamine` = 
        case_when((((`mtbA` == 1) | (`mtmB` == 1) | (`mtmC` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from dimethylamine`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from dimethylamine` = 
        case_when((((`mtbA` == 1) | (`mtbB` == 1) | (`mtbC` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from trimethylamine`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from trimethylamine` = 
        case_when((((`mtbA` == 1) | (`mttB` == 1) | (`mttC` == 1)) &
                    (`Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methanogenesis` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:anaerobic ammonia oxidation` = 
        case_when(((`hzsA` == 1) | (`hzsB` == 1) | (`hzsC` == 1) |
                   (`hdh` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation` = 
        case_when(((`Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA` == 1) |
                   (`Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:sulfide oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:sulfide oxidation` = 
        case_when(((`fccA` == 1) |
                   (`fccB` == 1) |
                   (`sqr` == 1)) ~ 1,
                  TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:sulfur oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:sulfur oxidation` = 
      case_when(((`dsrA` == 1) | (`dsrB` == 1) | (`dsrE` == 1) | (`dsrF` == 1) | (`dsrH` == 1)) ~ 1,
                TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:sulfite oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:sulfite oxidation` = 
      case_when(((`aprA` == 1) | (`aprB` == 1) |
                (`sat` == 1) |
                (`sorA` == 1) | (`sorB` == 1) |
                (`soeA` == 1) | (`soeB` == 1) | (`soeC` == 1)) ~ 1,
                TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:thiosulfate oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:thiosulfate oxidation` = 
      case_when(((`Sulfur_cycling_enzymes_(detailed)__soxA__soxA` == 1) | 
                (`soxB` == 1) | 
                (`Sulfur_cycling_enzymes_(detailed)__soxX__soxX` == 1) |
                (`Sulfur_cycling_enzymes_(detailed)__soxYZ__soxYZ_like_carrier` == 1) |
                (`doxA` == 1) | (`doxD` == 1) |
                (`tsdA` == 1)) ~ 1,
                TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation`) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation` = 
        case_when(((`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:foxABC` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:foxEYZ` == 1) |
                   (`pioA` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:Cyc2_repCluster1` == 1) |
                   (`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:sulfocyanin` == 1)) ~ 1,
            TRUE ~0)) %>%
dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:arsenite oxidation` = 
                                       case_when((`As_cycling__arxA__arxA` == 1) ~ 1,
                                                   TRUE ~0)) %>%
dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:Mn compounds as electron donor` = 
        case_when(((`Manganese_cycling__Manganese_oxidase_K06324__K06324` == 1) |
                   (`Manganese_cycling__Manganese_oxidase_K22348__K22348` == 1) |
                   (`Manganese_cycling__Manganese_oxidase_K22349__K22349` == 1) |
                   (`Manganese_cycling__Manganese_oxidase_K22350__K22350` == 1)) ~ 1,
            TRUE ~0)) %>%
dplyr::select(-`Resource Use:Chemotrophy:chemolithoautotrophy:hydrogenotrophy from H2/CO2`)

# final product, selected and ordered
bins2traits_final = bins2traits_final_temp %>%
  dplyr::select(id, taxonomy_cols, microtrait_finalselectcolumns)

write.table(bins2traits_final, 
            file = file.path(data_dir, "bins2traits_final.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
write.table(bins2traits_final, 
            file = file.path(data_dir, "bins2traits_final.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
write.table(bins2traits_final_temp, 
            file = file.path(data_dir, "bins2traits_final_temp.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

# add coverages
coverage_file = file.path(data_dir, "ER_allgenomes_allsample_coverm.txt")
coverage = read_coverm_genome(coverage_file)
coverage_cols = colnames(coverage$relabundance_withinmapped)
bins2traits_final_wcoverage = coverage$relabundance_withinmapped %>%
    rownames_to_column(var = "genome") %>% tibble::as_tibble() %>%
    dplyr::left_join(bins2traits_final, by = c("genome" = "id")) %>%
    dplyr::select(genome, taxonomy_cols, 
                  microtrait_finalselectcolumns, 
                  coverage_cols)
write.table(bins2traits_final_wcoverage, 
            file = file.path(data_dir, "bins2traits_final_wcoverage.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

# construct sample X trait matrix by weighting MAG level traits by coverage
source(file.path(base, "scripts/misc.R"))
coverage_file = file.path(data_dir, "ER_allgenomes_allsample_coverm.txt")
coverage = read_coverm_genome(coverage_file)

write.table(colnames(meancoverage), 
            file = file.path("/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript/results", "coverage_allcols.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

meancoverage = coverage[["meancoverage"]]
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

bins2traits_final = read.table(file = file.path(data_dir, "bins2traits_final.txt"), 
                               header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()


bins2traits_final_wcoverage = read.table(file = file.path(data_dir, "bins2traits_final_wcoverage.txt"), 
                                         header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()


# TEMPLATE
#dplyr::select(-``) %>%
#  dplyr::mutate(`` = 
#                                       case_when(((`` == 1) |
#                                                  (`` == 1) |
#                                                  (`` == 1) |
#                                                  (`` == 1) |
#                                                  (`` == 1)) ~ 1,
#                                                  TRUE ~0)) %>%


#### SCRATCH for QC checks
# for pmo/amo; OR METABOLIC and microtrait hmms
bins2traitshmm_megamatrix = bins2traitshmm_megamatrix %>%
  dplyr::mutate(`pmoA-amoA_OR` = case_when(((`Methane_metabolism__pmoA__pmoA` == 1) |
                                            (`pmoA-amoA` == 1)) ~ 1, TRUE ~ 0)) %>%
  dplyr::mutate(`pmoB-amoB_OR` = case_when(((`Methane_metabolism__pmoB__pmoB` == 1) |
                                            (`pmoB-amoB` == 1)) ~ 1, TRUE ~ 0)) %>%
  dplyr::mutate(`pmoC-amoC_OR` = case_when(((`Methane_metabolism__pmoC__pmoC` == 1) |
                                            (`pmoC-amoC` == 1)) ~ 1, TRUE ~ 0)) %>%
  dplyr::mutate(`pmo-amo_OR` = case_when((`pmoA-amoA_OR` == 1 |
                                          `pmoB-amoB_OR` == 1 |
                                          `pmoC-amoC_OR` == 1) ~ 1, TRUE ~ 0))
  #dplyr::mutate(`Resource Use:Lipid metabolism:lipases_sum` = 
  #  `lipase__lip__K01046` + `lipase__PLA2G__K01047` + `lipase__pldB__K01048` +
  #  `lipase__MGLL__K01054` + `lipase__pldA__K01058` + `lipase__plc__K01114` +
  #  `lipase__PLD1_2__K01115` + `lipase__capV__K06900` + `lipase__K06999__K06999` +
  #  `lipase__apeE__K12686` + `lipase__NAPEPLD__K13985` + `lipase__lipV__K19311` +
  #  `lipase__LMF1__K23555` + `lipase__cut6__K27360`)

#bins2traitshmm_megamatrix1 %>% pull(`Resource Use:Lipid metabolism:lipases_sum`)

# add taxonomy
bins2traitshmm_megamatrix = bins2traitshmm_megamatrix %>%
  dplyr::left_join(taxonomy, by = c("id" = "user_genome")) %>%
  dplyr::select(id, taxonomy_cols, everything())
write.table(bins2traitshmm_megamatrix, 
            file = file.path(data_dir, "bins2traitshmm_megamatrix.txt"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
write.table(bins2traitshmm_megamatrix, 
            file = file.path(data_dir, "bins2traitshmm_megamatrix.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

bins2traitshmm_megamatrix = read.table(file = file.path(data_dir, "bins2traitshmm_megamatrix.txt"), header = T, check.names = F, quote = "", sep = "\t") %>% tibble::as_tibble()
col1 = "mxaF"
col2 = "C1_metabolism__mxaF__mxaF_v2"
print(table(bins2traitshmm_megamatrix[, c(col1, col2)]))

col1="aceA"
table(bins2traitshmm_megamatrix[, col1])

# inspect some of the traits
# contingency table check
# col1 = ""
# col2 = ""
# table(bins2traitshmm_megamatrix[, c(col1, col2)])
all_cols=colnames(bins2traitshmm_megamatrix)
select_traitsrulesgenes = select_traitsrulesgenes()
## 0. pmo/amo select
amopmo_select = c("Nitrogen_cycling:Ammonia_Oxidation__amoA__amoA", "Nitrogen_cycling:Ammonia_Oxidation__amoB__amoB", "Nitrogen_cycling:Ammonia_Oxidation__amoC__amoC", "Nitrogen_cycling:Ammonia_Oxidation__amoA-pmoA__K10944", "Nitrogen_cycling:Ammonia_Oxidation__amoB-pmoB__K10945", "Nitrogen_cycling:Ammonia_Oxidation__amoC-pmoC__K10946",
"pmoA-amoA","pmoB-amoB", "pmoC-amoC", "pmoA-amoA_OR", "pmoB-amoB_OR","pmoC-amoC_OR", "pmo-amo_OR")
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", amopmo_select)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_amopmo.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

## 1. CO2 fixation
CO2fixation_select = c(select_traitsrulesgenes$CO2fixation__CalvinCycle_genes, 
                       "Carbon_fixation__Form_I__rubisco_form_I", 
                       "Carbon_fixation__Form_II__rubisco_form_II",
                       select_traitsrulesgenes$CO2fixation__3hydroxypropionatepathway_genes,
                       select_traitsrulesgenes$CO2fixation__3hydroxypropionate4hydroxybutyrate_genes,
                       select_traitsrulesgenes$CO2fixation__dicarboxylatehydroxybutyrate_genes,
                       select_traitsrulesgenes$CO2fixation__reductiveacetylCoA_genes,
                       select_traitsrulesgenes$CO2fixation__reductivecitricacid_genes,
                       select_traitsrulesgenes$CO2fixation__carboxysome_genes)

towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", CO2fixation_select)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_CO2fixation1.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

## 2. S
sulfur_select = select_traitsrulesgenes$sulfurcycle_genes
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", sulfur_select)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_sulfur.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
## 3. Metal
misc_metal_genes = select_traitsrulesgenes$misc_metal_genes
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", misc_metal_genes)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_misc_metal_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
## 4. C single - methane
Csingle_select = c(select_traitsrulesgenes$methaneoxidation_genes,
                   "Methane_metabolism__mmoB__K16160", "Methane_metabolism__mmoD__K16162",
                   #select_traitsrulesgenes$methanoloxidation_genes,
                   "C1_metabolism__mxaF__mxaF_v2", "mxaJ", "mxaG", "mxaI", "mxaA", 
                   "mxaC", "mxaD", "mxaK", "mxaL", "xoxF", "C1_metabolism__xoxF_v2",
                   select_traitsrulesgenes$methanogenesislowerbranch_genes,
                   #select_traitsrulesgenes$methanogenesisacetoclastic_genes,
                   "ackA", "Fermentation__ack__K00925", "pta1", "Fermentation__pta__K00625", "pta2", "cdhC",
                   "acsC", "Carbon_fixation__cdhE__K00197",  "acsD", "Carbon_fixation__cdhD__K00194",
                   select_traitsrulesgenes$methanogenesishydrogenotrophic_genes,
                   select_traitsrulesgenes$methanogenesismethylotrophic_genes,
                   "C1_metabolism__mdh__K00093", 
                   "Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__mauA__K15228",
                   "Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__mauB__K15229",
                   # Dove: Formaldehyde oxidation: fdhA||fghA||frmA||mycoS_dep_FDH||fae
                   "fdhA", "C1_metabolism__fdhA__K00148",
                   "C1_metabolism__frmA__K00121", "C1_Metabolism__frmB__K01070", "fae", "fae-hps",
                   # Dove: Formate oxidation: fdhA|fdhB|fdoG|fdwB|fdoH
                   "C1_Metabolism__fdh__K00122", "C1_metabolism__fdoG__K00123", "C1_metabolism__fdoH__K00124", "C1_metabolism__fdhB__K00125",
                   "C1_metabolism__fdwB__K22515", "C1_metabolism__fdhA__K22516",
                   "C1_metabolism__coxS__K03518", "C1_metabolism__coxM__K03519", "C1_metabolism__coxL__coxL_v2")
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", Csingle_select)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_Csingle_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

## 5. Nitrogen	
nitrogen_genes = c("narB", "Nitrate_Reduction__narB__K00367",
                   "nasA", "Nitrate_Reduction__nasA__K00372",
                   "narG", "Nitrogen_cycling__narG__K00370", "Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA",
                   "narH", "Nitrogen_cycling__narH__K00371", "Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB",
                   "narI_dsrM", 
                   "napA", "Nitrogen_cycling__napA__K02567",
                   "napB", "Nitrogen_cycling__napB__K02568",
                   "nirS", "Nitrogen_cycling__nirS__nitrite_reductase_nirS",
                   "nirK", "Nitrogen_cycling__nirK__K00368",
                   "norB", "Nitrogen_cycling__norB__nitric_oxide_reductase_norB",
                   "norC", "Nitrogen_cycling__norC__nitric_oxide_reductase_norC",
                   "norV", "norW", 
                   "nosZ", "Nitrogen_cycling__nosZ__K00376",
                   "Nitrogen_cycling__nosD__PF05048",
                   "nifD", "Nitrogen_cycling__nifD__K02586",
                   "nifK", "Nitrogen_cycling__nifK__K02591",
                   "nifH", "Nitrogen_cycling__nifH__K02588",
                   "anfG", "Nitrogen_cycling__anfG__K00531",
                   "Nitrogen_cycling__anfD__TIGR01861", "Nitrogen_cycling__anfK__TIGR02931",
                   "vnfD", "Nitrogen_cycling__vnfD__K22896",
                   "vnfG", "Nitrogen_cycling__vnfG__K22898",
                   "vnfK", "Nitrogen_cycling__vnfK__K22897",
                   "vnfH",
                   "pmoA-amoA", "pmoB-amoB", "pmoC-amoC",
                   # use Nitrogen_cycling:Ammonia_Oxidation__hao__K10535-microtrait too strict
                   "hao", "Nitrogen_cycling:Ammonia_Oxidation__hao__K10535",
                   "nirA", "Nitrite_Reduction__nirA__K00366",
                   "nirB", "Nitrogen_cycling__nirB__K00362",
                   "nirD", "Nitrogen_cycling__nirD__K00363",
                   "nrfA", "Nitrogen_cycling__nrfA__K03385",
                   "nrfH", "Nitrogen_cycling__nrfH__K15876",
                   "Nitrogen_cycling__nrfD__K04015",
                   "hzsA", "hzsB", "hzsC", "Nitrogen_cycling__hzsA__hydrazine_synthase_hzsA",
                   "hdh", "Nitrogen_cycling__hzoA__hydrazine_oxidase_hzoA",
                   "aspB", "aspC", "yhdR", "gudB", "gdh2", "gdhA_1", "gdhA_2", "gltB", "gltD", "gltS1", "glnA",
                   "nrtA", "nrtB", "nrtC", "nrtD", "ptsP", "ptsO", "ntrEIIA", 
                   "urtB", "urtD", "urtE", "urtA", "urtC")

towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", nitrogen_genes)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_nitrogen_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

ETC_genes = c(select_traitsrulesgenes$ETCI_genes, select_traitsrulesgenes$ETCII_genes, select_traitsrulesgenes$ETCIII_genes, select_traitsrulesgenes$ETCIV_genes)
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", ETC_genes)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_ETC_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

methanogenesis_genes = c("mcrA", "mcrB", "mcrC", "mcr2", "mcrG", "mcrD",
                         "fwdA", "fwdB", "fwdC", "fwdD", "fwdF", "fwdH", "fwdG", "fwdE", "ftr", "mtdch", "hmd",
                         "cdhC", "acsC", "acsD", "mmtsA", "mtaB", "mtaC", 
                         "torA", "torZ", "torC", "torY", "mtbA", "mtmB", "mtmC", 
                         "mtbA", "mtbB", "mtbC", 
                         "mtbA", "mttB", "mttC")
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", methanogenesis_genes)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_methanogenesis_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)

## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to acetone
# ('atoA' | 'atoD' | 'ydiF') ('adc')
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to lactate and ethanol
# ('ldh')('adh' | 'adhP' | 'adhE' | 'exaA' | 'yiaY')
# Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to alcohols
## (('pyruvate->ethanol') | ('pyruvate->butyleneglycol') | ('acetone->isopropanol') | ('pyruvate->butanol'))
# ('pyruvate->ethanol'): (('('pdc')') & ('('adh' | 'adhP' | 'adhE' | 'exaA' | 'yiaY')'))
# ('pyruvate->butyleneglycol'): (('('aclSlarge' | 'aclSsmall_1' | 'aclSsmall_2')') & ('('alsD')') & ('('butB')'))
# ('acetone->isopropanol'): ('isopadh')
# ('pyruvate->butanol')): (('('pflD')') & ('('bdhAB')'))
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to SCFAs
# (1.('pyruvate->butanoate') | 2.('propionate fermentation_succinatepathway') | 3. ('pyruvate->acetate'))
# (('pyruvate->acetyl-CoA+formate') & ('butanoyl phosphate->butanoate')) |
# (('R-methylmalonyl-CoA<->succinyl-CoA') & ('S-methylmalonyl-CoA<->R-methylmalonyl-CoA') & ('propanoyl phosphate->propionate')) |
# (('poxB') | ('acetyl-CoA->acetate'))
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to butylene glycol
# (('pyruvate->acetolactate') & ('acetolactate->acetoin') & ('acetoin->butyleneglycol'))
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to isobutanol
# (('pflD') & (('bdhAB'))
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate
# ahy has zero count
# (('('ahy')') & ('('aldh')') & ('('pta1' | 'pta2' | 'pta3')') & ('('ackA')'))
## Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate and ethanol
# (('acetylene->acetate') & ('acetylene->ethanol'))
# (('('ahy')') & ('('aldh')') & ('('pta1' | 'pta2' | 'pta3')') & ('('ackA')')) &
# (('('ahy')') & ('('adh' | 'adhP' | 'adhE' | 'exaA' | 'yiaY')'))
fermentation_genes = c("pflD", "bdhAB",
                       "ahy", "aldh", "pta1", "pta2", "pta3", "ackA",
                       "adh", "adhP", "adhE", "exaA", "yiaY")
towrite_temp = bins2traitshmm_megamatrix[, c("id", "classification", fermentation_genes)]
write.table(towrite_temp, 
            file = file.path("~/Desktop/bins2traitshmm_megamatrix_fermentation_genes.xls"), 
            sep = "\t", row.names = F, col.names = T, quote = F)
