library(microtrait)
library(dplyr)
library(tidyverse)
library(readxl)

# define traits based on HMM hits
# when this script is updated, the megamatrix needs to be updated from prepare_analysis_inputs.R
base = "/Users/ukaraoz/Work/EastRiver/synthesis/scripts/neon_manuscript/data/additional_hmms"

# read domtblout outputs (genome x hmm database)
domtblout_dir = file.path(base, "domtblout.out.all_additional_hmms_v4")
domtblout_files = list.files(domtblout_dir, full.names = T)

# read the ids for all the hmms
all_additional_hmms_v4_names = read.table(file.path(base, "all_additional_hmms_v4_names"), check.names = F, header = F, quote = "", sep = "\t") %>% as_tibble()

# hmm_info_file
hmm_info_file = "/Users/ukaraoz/Work/soil-column-warming/mg/additional_hmms/microtrait-candidate-hmms.xlsx"
hmm_info = readxl::read_excel(hmm_info_file, sheet = "microtrait-candidate-hmms", col_types = "text")
hmm_info = hmm_info %>% dplyr::filter(class1 != "redundant-remove later" & class1 != "placeholder")

results_temp = parallel::mclapply(1:length(domtblout_files),
                   function(i) {
                      domtblout = microtrait:::read.domtblout(domtblout_files[i])
                      genes_detected_table = microtrait:::detect.genes.fromdomtblout(domtblout, cov_threshold = 80)
                      id = sub(".all_additional_hmms_v4.domtblout", "", basename(domtblout_files[i]))
                      cbind(id = id, genes_detected_table)
                    },
                   mc.cores = 1)
results = do.call("rbind", results_temp)
# add the hmms for non hits: long to wide then wide to long
bins2hmmhits_temp = results %>% 
  dplyr::select(id, hmm_name) %>%
  dplyr::count(id, hmm_name, name = "count") %>%
  dplyr::mutate(hmm_name = factor(hmm_name, levels = all_additional_hmms_v4_names %>% pull(V1))) %>%
  tidyr::pivot_wider(names_from = hmm_name, 
                     values_from = count, 
                     values_fill = 0, 
                     names_expand = T)

# rename the columns
lookup_df = colnames(bins2hmmhits_temp) %>% as_tibble() %>% 
  dplyr::right_join(hmm_info, by = c("value" = "hmm")) %>% 
  dplyr::select(value, column_header) %>%
  dplyr::rename(old_name = value, new_name = column_header) %>%
  as.data.frame()
lookup_vector <- deframe(lookup_df[c("new_name", "old_name")])
bins2hmmhits <- bins2hmmhits_temp %>% 
  rename(!!! lookup_vector)

# OBSOLETE-don't pick just keep everything
# now pick traits from these hits
# if a trait below is added, update this list
traits = c("Resource Use:Amino acid utilization:4-aminobutyrate aminotransferase and related aminotransferases",
           "Resource Use:Amino acid utilization:Aspartate/tyrosine/aromatic aminotransferase",
           "Resource Use:Amino acid utilization:Branched chain amino acid aminotransferase",
           "Resource Use:Amino acid utilization:Histidinol phosphate/aromatic aminotransferase",
           "Resource Use:Amino acid utilization:Phosphoserine aminotransferase",
           "Resource Use:Amino acid utilization:Resource Use:Amino acid utilization:Ornithine/acetylornithine aminotransferase",
           "Resource Use:Amino acid utilization:Serine-pyruvate/archaeal aspartate aminotransferase",
           "Resource Use:Amino acid utilization:class I and II aminotransferase",
           "Resource Use:Ammonia scavenging from cyanate",
           "Resource Use:Ammonia scavenging from formamide",
           "Resource Use:Ammonia scavenging from methylamine",
           "Resource Use:Ammonia scavenging from nitriles",
           "Resource Use:Ammonia scavenging from urea",
           "Resource Use:Aromatics degradation",
           "Resource Use:Chemotrophy:chemolithoautotrophy:Mn compounds as electron donor",
           "Resource Use:Chlorite reduction",
           "Resource Use:Complex carbon degradation:Amylolytic enzymes",
           "Resource Use:Complex carbon degradation:Cellulose degrading",
           "Resource Use:Complex carbon degradation:Chitin degrading",
           "Resource Use:Complex carbon degradation:Endohemicellulases",
           "Resource Use:Complex carbon degradation:Hemicullulose debranching",
           "Resource Use:Complex carbon degradation:Other oligosaccharide degrading",
           "Resource Use:Fatty acid degradation",
           "Resource Use:H2 oxidation and/or production",
           "Resource Use:Halogenated compounds breakdown:chlorinated phenol breakdown",
           "Resource Use:Halogenated compounds breakdown:ethylene dichloride breakdown",
           "Resource Use:Halogenated compounds breakdown:tetrachloroethene breakdown",
           "Resource Use:Halogenated compounds breakdown:tetrachlorohydroquinone breakdown",
           "Resource Use:Lipid metabolism:esterases",
           "Resource Use:Lipid metabolism:lipases",
           "Resource Use:Nitrile degradation to amides",
           "Resource Use:Perchlorate reduction",
           "Resource Use:Salvage pathways:ATP-dependent Lon protease",
           "Resource Use:Salvage pathways:Methionine salvage",
           "Resource Use:Salvage pathways:Purine salvage",
           "Resource Use:Salvage pathways:Pyrimidine salvage",
           "Resource Use:aerobic CO oxidation",
           "Resource Use:Storage compound biosynthesis:PHA/PHB",
           "Resource Use:Storage compound biosynthesis:TAG",
           "Resource Use:Storage compound biosynthesis:cyanophycin",
           "Resource Use:Storage compound biosynthesis:glycogen",
           "Resource Use:Storage compound biosynthesis:polyphosphate",
           "Resource Use:Storage compound biosynthesis:trehalose",
           "Resource Use:Storage compound degradation:PHA/PHB",
           "Resource Use:Storage compound degradation:TAG",
           "Resource Use:Storage compound degradation:cyanophycin",
           "Resource Use:Storage compound degradation:glycogen",
           "Resource Use:Storage compound degradation:polyphosphate",
           "Resource Use:Storage compound degradation:trehalose",
           "Resource Use:Formate oxidation fdh",
           "Resource Use:Formate oxidation fdoG",
           "Resource Use:Formate oxidation fdh or fdoG",
           "Resource Use:Formaldehyde oxidation direct",
           "Resource Use:Formaldehyde oxidation glutathione pathway",
           "Resource Use:Formaldehyde oxidation THMPT pathway",
           "Resource Use:Formaldehyde oxidation mycothiol pathway",
           "Resource Use:Formaldehyde oxidation"
           )

bins2additionaltraits = bins2hmmhits %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:TAG` = case_when((`TAG_biosynthesis:wax_ester__wax_dgat__K00635` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:PHA/PHB` = case_when(((`PHA_biosynthesis:(R)-3-Hydroxybutanoyl-CoA->PHB__phaC__K03821` == 1) |
                                                                     (`PHA_biosynthesis:(R)-3-Hydroxybutanoyl-CoA->PHB__phaE__K22881` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose-TPS-TPP` = case_when(((`trehalose_biosynthesis:TPS-TPP__otsA__K00697` == 1) |
                                                                                            (`trehalose_biosynthesis:TPS-TPP__otsB__K01087` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose-TreY-TreZ` = case_when(((`trehalose_biosynthesis:TreY-TreZ__treY__K06044` == 1) |
                                                                                             (`trehalose_biosynthesis:TreY-TreZ__treZ__K01236` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose-treS` = case_when((`Complex_carbon_degradation__alpha-amylase__K05343` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose-treP` = case_when((`trehalose_biosynthesis:TreP__treP__K05342` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose-treT` = case_when((`trehalose_biosynthesis:TreT__treT__K13057` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:trehalose` = case_when(((`trehalose_biosynthesis:TPS-TPP__otsA__K00697` == 1) |
                                                                                    (`trehalose_biosynthesis:TPS-TPP__otsB__K01087` == 1) |
                                                                                    (`trehalose_biosynthesis:TreY-TreZ__treY__K06044` == 1) |
                                                                                    (`trehalose_biosynthesis:TreY-TreZ__treZ__K01236` == 1) |
                                                                                    (`Complex_carbon_degradation__alpha-amylase__K05343` == 1) |
                                                                                    (`trehalose_biosynthesis:TreP__treP__K05342` == 1) |
                                                                                    (`trehalose_biosynthesis:TreT__treT__K13057` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:glycogen-glgC pathway` = case_when(((`glycogen_biosynthesis:glgC_pathway:alpha-D-Glucose_1-phosphate->ADP_glucose__glgC__K00975` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_1__K00703` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_2__K20812` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:amylose->glycogen__glgB__K00700` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:amylose->glycogen__K16149__K16149` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:glycogen-glgE pathway` = case_when((`glycogen_biosynthesis:glgE_pathway__glgE__K16147` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:glycogen` = case_when(((`glycogen_biosynthesis:glgC_pathway:alpha-D-Glucose_1-phosphate->ADP_glucose__glgC__K00975` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_1__K00703` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_2__K20812` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:amylose->glycogen__glgB__K00700` == 1) |
                                                                      (`glycogen_biosynthesis:glgC_pathway:amylose->glycogen__K16149__K16149` == 1) |
                                                                      (`glycogen_biosynthesis:glgE_pathway__glgE__K16147` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:polyphosphate` = case_when(((`polyphosphate_biosynthesis__ppk1__K00937` == 1) |
                                                                           (`polyphosphate_biosynthesis__ppk2__K22468` == 1)) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Stress Tolerance:General:Storage compound biosynthesis:cyanophycin` = case_when((`cyanophycin_biosynthesis__cphA__K03802` == 1) ~ 1,
                                                                 TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:TAG` = case_when(((`lipase__lip__K01046` == 1) |
                                                                (`lipase__MGLL__K01054` == 1)) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:PHA/PHB` = case_when((`PHA_degradation:PHB->(R)-3-((R)-3-Hydroxybutanoyloxy)butanoate__phaZ__K05973` == 1) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:trehalose` = case_when(((`trehalose_degradation:trehalose->glucose__treA_treF_treH__K01194` == 1) |
                                                                                   (`trehalose_degradation:trehalose->glucose__E3.2.1.28__K22934` == 1)) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:glycogen` = case_when(((`glycogen degradation:glgP__K00688` == 1) |
                                                                                  (`glycogen degradation:K16153` == 1) |
                                                                                  (`glycogen degradation:glgX__K02438` == 1)) ~ 1,
                                                                    TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:polyphosphate` = case_when((`polyphosphate_degradation__ppx_gppA__K01524` == 1) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Storage compound degradation:cyanophycin` = case_when((`cyanophycin_degradation__cphB__K13282` == 1) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Salvage pathways:Purine salvage` = case_when(((`purine_salvage:_adenine:_AMP<>adenine__apt__K00759` == 1) |
                                                                            (`purine_salvage:_guanine:_guanine->GMP__hpt__K00760` == 1) |
                                                                            (`purine_salvage:_guanine:_guanine->GMP__tilS_hprT__K15780` == 1)) ~ 1,
                                                                    TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Salvage pathways:Pyrimidine salvage` = case_when((`pyrimidine salvage:uracil + PRPP -> UMP + pyrophosphate__upp__K00761` == 1) ~ 1,
                                                                        TRUE ~0)) %>%
  
  dplyr::mutate(`Resource Use:Salvage pathways:Methionine salvage` = 
                                      case_when(((`methionine_degradation__mtnN__K01243` == 1) |
                                                 (`methionine_degradation__mtnK__K00899` == 1) |
                                                 (`methionine_degradation__mtnA__K08963` == 1) |
                                                 (`methionine_degradation__mtnB__K08964` == 1) |
                                                 (`methionine_degradation__mtnC__K09880` == 1) |
                                                 (`methionine_degradation__mtnW__K08965` == 1) |
                                                 (`methionine_degradation__mtnX__K08966` == 1) |
                                                 (`methionine_degradation__mtnD__K08967` == 1) |
                                                 (`methionine_degradation__mtnE__K08969` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Salvage pathways:ATP-dependent Lon protease` = 
                                      case_when(((`protein_recycling:lon__lon__K01338` == 1) |
                                                 (`protein_recycling:lon__lonB__K04076` == 1) |
                                                 (`protein_recycling:lon__lonH__K04770` == 1) |
                                                 (`protein_recycling:lon__K07177__K07177` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Lipid metabolism:lipases` = 
                                      case_when(((`lipase__lip__K01046` == 1) |
                                                 (`lipase__PLA2G__K01047` == 1) |
                                                 (`lipase__pldB__K01048` == 1) |
                                                 (`lipase__MGLL__K01054` == 1) |
                                                 (`lipase__pldA__K01058` == 1) |
                                                 (`lipase__plc__K01114` == 1) |
                                                 (`lipase__PLD1_2__K01115` == 1) |
                                                 (`lipase__capV__K06900` == 1) |
                                                 (`lipase__K06999__K06999` == 1) |
                                                 (`lipase__apeE__K12686` == 1) |
                                                 (`lipase__NAPEPLD__K13985` == 1) |
                                                 (`lipase__lipV__K19311` == 1) |
                                                 (`lipase__LMF1__K23555` == 1) |
                                                 (`lipase__cut6__K27360` == 1)) ~ 1,
                                        TRUE ~0)) %>%                                  
  dplyr::mutate(`Resource Use:Lipid metabolism:esterases` = 
                                      case_when(((`esterase__yvaK__K03928` == 1) |
                                                 (`esterase__estD__K24085` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:4-aminobutyrate aminotransferase and related aminotransferases` = 
                                      case_when(((`Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__K00823` == 1) |
                                                 (`Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__K07250` == 1) |
                                                 (`Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__K13524` == 1) |
                                                 (`Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__K14268` == 1) |
                                                 (`Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__K03918` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Resource Use:Amino acid utilization:Ornithine/acetylornithine aminotransferase` = 
                                      case_when(((`Amino_acid_utilization__ornithine/acetylornithine_aminotransferase__K00819` == 1) |
                                                 (`Amino_acid_utilization__ornithine/acetylornithine_aminotransferase__K00821` == 1) |
                                                 (`Amino_acid_utilization__ornithine/acetylornithine_aminotransferase__K05830` == 1) |
                                                 (`Amino_acid_utilization__ornithine/acetylornithine_aminotransferase__K00840` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Branched chain amino acid aminotransferase` = 
                                      case_when(((`Amino_acid_utilization__branched-chain_amino_acid_aminotransferase/4-amino-4-deoxychorismate_lyase__K00826` == 1) |
                                                 (`Amino_acid_utilization__branched-chain_amino_acid_aminotransferase/4-amino-4-deoxychorismate_lyase__K02619` == 1) |
                                                 (`Amino_acid_utilization__branched-chain_amino_acid_aminotransferase/4-amino-4-deoxychorismate_lyase__K03342` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Aspartate/tyrosine/aromatic aminotransferase` = 
                                      case_when(((`Amino_acid_utilization__aspartate/tyrosine/aromatic_aminotransferase__K00812` == 1) |
                                                 (`Amino_acid_utilization__aspartate/tyrosine/aromatic_aminotransferase__K00813` == 1) |
                                                 (`Amino_acid_utilization__aspartate/tyrosine/aromatic_aminotransferase__K11358` == 1) |
                                                 (`Amino_acid_utilization__aspartate/tyrosine/aromatic_aminotransferase__K00832` == 1)) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:class I and II aminotransferase` = 
                                      case_when((`Amino_acid_utilization__aminotransferase_class_I_and_II__K05825` == 1) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Histidinol phosphate/aromatic aminotransferase` = 
                                      case_when((`Amino_acid_utilization__histidinol-phosphate/aromatic_aminotransferase__K00817` == 1) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Serine-pyruvate/archaeal aspartate aminotransferase` = 
                                      case_when((`Amino_acid_utilization__serine-pyruvate_aminotransferase/archaeal_aspartate_aminotransferase__K00830` == 1) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Amino acid utilization:Phosphoserine aminotransferase` = 
                                      case_when((`Amino_acid_utilization__phosphoserine_aminotransferase__K00831` == 1) ~ 1,
                                        TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Fatty acid degradation` = 
                                       case_when(((`Fatty_acid_degradation__acyl-CoA_dehydrogenase__K00255` == 1) |
                                                  (`Fatty_acid_degradation__acyl-CoA_dehydrogenase__K06445` == 1) |
                                                  (`Fatty_acid_degradation__acyl-CoA_dehydrogenase__K06446` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Aromatics degradation` = 
                                       case_when(((`Aromatics_degradation__catA__K03381` == 1) |
                                                  (`Aromatics_degradation__ubiX__K03186` == 1) |
                                                  (`Aromatics_degradation__bsdC__K01612` == 1) |
                                                  (`Aromatics_degradation__bcrC__K04112` == 1) |
                                                  (`Aromatics_degradation__bcrB__K04113` == 1) |
                                                  (`Aromatics_degradation__bcrA__K04114` == 1) |
                                                  (`Aromatics_degradation__bcrD__K04115` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Cellulose degrading` = 
                                       case_when(((`Complex_carbon_degradation__cellobiosidase__K19668` == 1) |
                                                  (`Complex_carbon_degradation__cellulase__K01179` == 1) |
                                                  (`Complex_carbon_degradation__cellulase__K20542` == 1) |
                                                  (`Complex_carbon_degradation__beta-glucosidase__K01188` == 1) |
                                                  (`Complex_carbon_degradation__beta-glucosidase__K05349` == 1) |
                                                  (`Complex_carbon_degradation__beta-glucosidase__K05350` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Hemicullulose debranching` = 
                                       case_when(((`Complex_carbon_degradation__arabinosidase__K01209` == 1) |
                                                  (`Complex_carbon_degradation__arabinosidase__K15921` == 1) |
                                                  (`Complex_carbon_degradation__beta-glucuronidase__K01195` == 1) |
                                                  (`Complex_carbon_degradation__alpha-L-rhamnosidase__K05989` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Endohemicellulases` = 
                                       case_when(((`Complex_carbon_degradation__mannan_endo-1,4-beta-mannosidase__K01218` == 1) |
                                                  (`Complex_carbon_degradation__mannan_endo-1,4-beta-mannosidase__K19355` == 1) |
                                                  (`Complex_carbon_degradation__alpha-D-xyloside_xylohydrolase__K01811` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Amylolytic enzymes` = 
                                       case_when(((`Complex_carbon_degradation__alpha-amylase__K01176` == 1) |
                                                  (`Complex_carbon_degradation__alpha-amylase__K05343` == 1) |
                                                  (`Complex_carbon_degradation__alpha-amylase__K07405` == 1) |
                                                  (`Complex_carbon_degradation__glucoamylase__K01178` == 1) |
                                                  (`Complex_carbon_degradation__pullulanase__K01200` == 1) |
                                                  (`Complex_carbon_degradation__isoamylase__K01214` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Chitin degrading` = 
                                       case_when(((`Complex_carbon_degradation__chitiniase__K01183` == 1) |
                                                  (`Complex_carbon_degradation__chitiniase__K13381` == 1) |
                                                  (`Complex_carbon_degradation__hexosaminidase__K01207` == 1) |
                                                  (`Complex_carbon_degradation__hexosaminidase__K12373` == 1) |
                                                  (`Complex_carbon_degradation__hexosaminidase__K14459` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Complex carbon degradation:Other oligosaccharide degrading` = 
                                       case_when(((`Complex_carbon_degradation__beta-xylosidase__K01198` == 1) |
                                                  (`Complex_carbon_degradation__beta-mannosidase__K01192` == 1) |
                                                  (`Complex_carbon_degradation__beta-galactosidase__K01190` == 1) |
                                                  (`Complex_carbon_degradation__beta-galactosidase__K12111` == 1) |
                                                  (`Complex_carbon_degradation__beta-galactosidase__K12308` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Halogenated compounds breakdown:ethylene dichloride breakdown` = 
                                       case_when((`Halogenated_compound_utilization__E3.8.1.2__K01560` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Halogenated compounds breakdown:tetrachlorohydroquinone breakdown` = 
                                       case_when((`Halogenated_compound_utilization__pcpC__K15241` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Halogenated compounds breakdown:chlorinated phenol breakdown` = 
                                       case_when((`Halogenated_compound_utilization__cprA__K21566` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Halogenated compounds breakdown:tetrachloroethene breakdown` = 
                                       case_when((`Halogenated_compound_utilization__pceA__K21647` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Halogenated compounds degradation` =
                                       case_when(((`Resource Use:Halogenated compounds breakdown:ethylene dichloride breakdown` == 1) |
                                                  (`Resource Use:Halogenated compounds breakdown:tetrachlorohydroquinone breakdown` == 1) |
                                                  (`Resource Use:Halogenated compounds breakdown:chlorinated phenol breakdown` == 1) |
                                                  (`Resource Use:Halogenated compounds breakdown:tetrachloroethene breakdown` == 1)) ~ 1,
                                                 TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Perchlorate reduction` = case_when(((`Perchlorate_reduction__pcrA__TIGR03479` == 1) |
                                                                  (`Perchlorate_reduction__pcrB__TIGR03478` == 1)) ~ 1,
                                                                TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Chlorite reduction` = 
                                       case_when((`Chlorite_reduction__cld__K09162` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Arsenite reduction for detoxification` = case_when(((`As_cycling__arsC_(grx)__arsC_glut` == 1) |
                                                                                  (`As_cycling__arsC_(trx)__arsC_thio` == 1)) ~ 1,
                                                                TRUE ~0)) %>%
  # nitrile to amide
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Nitrile degradation to amides` = 
    case_when(((`Nitrile_hydration__nthA__K01721` == 1) |
               (`Nitrile_hydration__nthB__K20807` == 1)) ~ 1,
               TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Ammonia scavenging from cyanate` = 
                                       case_when((`Small_Molecule_Metabolism_/_Ammonia_Scavenging__cynS__K01725` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Ammonia scavenging from nitriles` = 
                                       case_when((`Small_Molecule_Metabolism_/_Ammonia_Scavenging__nit__K01501` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Ammonia scavenging from urea` = 
                                       case_when(((`Small_Molecule_Metabolism_/_Ammonia_Scavenging__ureA__K01430` == 1) |
                                                  (`Small_Molecule_Metabolism_/_Ammonia_Scavenging__ureB__K01429` == 1) |
                                                  (`Small_Molecule_Metabolism_/_Ammonia_Scavenging__ureC__K01428` == 1) |
                                                  (`Small_Molecule_Metabolism_/_Ammonia_Scavenging__ureAB__K14048` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Ammonia scavenging from formamide` = 
                                       case_when((`Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__amiF__K01455` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate degradation:Ammonia scavenging from methylamine` = 
                                       case_when(((`Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__qhpA__K08685` == 1) |
                                                  (`Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__mauA__K15228` == 1) |
                                                  (`Small_Molecule_Metabolism_/_Ammonia_Scavenging_/_C1_Metabolism__mauB__K15229` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:H2 oxidation and/or production` = 
                                       case_when(((`Hydrogenases__fefe-group-a13__fefe-group-a13` == 1) |
                                                  (`Hydrogenases__fefe-group-a2__fefe-group-a2` == 1) |
                                                  (`Hydrogenases__fefe-group-a4__fefe-group-a4` == 1) |
                                                  (`Hydrogenases__fefe-group-b__fefe-group-b` == 1) |
                                                  (`Hydrogenases__fefe-group-c1__fefe-group-c1` == 1) |
                                                  (`Hydrogenases__fefe-group-c2__fefe-group-c2` == 1) |
                                                  (`Hydrogenases__fefe-group-c3__fefe-group-c3` == 1) |
                                                  (`Hydrogenases__fe__fe` == 1) |
                                                  (`Hydrogenases__nife-group-1__nife-group-1` == 1) |
                                                  (`Hydrogenases__nife-group-2ade__nife-group-2ade` == 1) |
                                                  (`Hydrogenases__nife-group-2bc__nife-group-2bc` == 1) |
                                                  (`Hydrogenases__nife-group-3abd__nife-group-3abd` == 1) |
                                                  (`Hydrogenases__nife-group-3c__nife-group-3c` == 1) |
                                                  (`Hydrogenases__nife-group-4a-g__nife-group-4a-g` == 1) |
                                                  (`Hydrogenases__nife-group-4hi__nife-group-4hi` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:aerobic CO oxidation` = 
                                       case_when((`C1_metabolism__coxL__K03520` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formate oxidation` = 
                                       case_when(((`C1_Metabolism__fdh__K00122` == 1) |
                                                  (`C1_metabolism__fdoG__K00123` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation direct` = 
                                       case_when((`C1_metabolism__fdhA__K00148` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation glutathione pathway` = 
                                       case_when(((`C1_Metabolism__gfa__K03396` == 1) |
                                                  (`C1_metabolism__frmA__K00121` == 1) |
                                                  (`C1_Metabolism__frmB__K01070` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation THMPT pathway` = 
                                       case_when(((`C1_metabolism__fae__K10713` == 1) |
                                                  (`C1_Metabolism__fae-hps__K13812` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation mycothiol pathway` = 
                                       case_when((`C1_Metabolism__mscR__K00153` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation` = 
                                       case_when(((`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation direct` == 1) |
                                                  (`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation glutathione pathway` == 1) |
                                                  (`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation THMPT pathway` == 1) |
                                                  (`Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:formaldehyde oxidation mycothiol pathway` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:foxABC` = 
                                       case_when(((`Iron_cycling__FoxA__FoxA` == 1) |
                                                  (`Iron_cycling__FoxB__FoxB` == 1) |
                                                  (`Iron_cycling__FoxC__FoxC` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:foxEYZ` = 
                                       case_when(((`Iron_cycling__FoxE__FoxE` == 1) |
                                                  (`Iron_cycling__FoxY__FoxY` == 1) |
                                                  (`Iron_cycling__FoxZ__FoxZ` == 1)) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:Cyc2_repCluster1` = 
                                       case_when((`Iron_cycling__Cyc2_repCluster1__Cyc2_repCluster1` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron oxidation:sulfocyanin` = 
                                       case_when((`Iron_cycling__sulfocyanin__sulfocyanin` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  # pioA: use microtrait hmm-haven't run KO version
  # DRAM: IronOxidation	[Cyc2 | PioA | Fe:sulfocyanin | foxEYZ | foxABC] & 
  #                     [Microaerophillic | Aerobe | sulfatereducer | Denitrifier | Phototroph]
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:mtrCAB` = 
                                       case_when(((`Iron_cycling__MtrA__MtrA` == 1) &
                                                  (`Iron_cycling__MtrB_TIGR03509__MtrB_TIGR03509` == 1) &
                                                  (`Iron_cycling__MtrC_TIGR03507__MtrC_TIGR03507` == 1)) ~ 1,
                                                  TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcF` = 
                                       case_when((`Iron_cycling__OmcF__OmcF` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcS` = 
                                       case_when((`Iron_cycling__OmcS__OmcS` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:omcZ` = 
                                       case_when((`Iron_cycling__OmcZ__OmcZ` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:FmnA` = 
                                       case_when((`Iron_cycling__FmnA__FmnA` == 1) ~ 1,
                                                   TRUE ~0)) %>%
  dplyr::mutate(`Resource Use:Chemotrophy:chemolithoautotrophy:iron reduction:DFE_operons` = 
    case_when(((`Iron_cycling__DFE_0448__DFE_0448` == 1) |
               (`Iron_cycling__DFE_0449__DFE_0449` == 1) |
               (`Iron_cycling__DFE_0450__DFE_0450` == 1) |
               (`Iron_cycling__DFE_0451__DFE_0451` == 1) |
               (`Iron_cycling__DFE_0461__DFE_0461` == 1) |
               (`Iron_cycling__DFE_0462__DFE_0462` == 1) |
               (`Iron_cycling__DFE_0463__DFE_0463` == 1) |
               (`Iron_cycling__DFE_0464__DFE_0464` == 1) |
               (`Iron_cycling__DFE_0465__DFE_0465` == 1)) ~ 1,
        TRUE ~0)) %>%
  # IronReduction	IronReductionGenes & ETC50
  ## IronReductionGenes	mtrCAB | Fe:omcF | Fe:omcS | Fe:omcZ | Fe:DFE_operons | Fe:FmnA
  ## DFE_operons	Fe:DFE_0448 | Fe:DFE_0449 | Fe:DFE_0450 | Fe:DFE_0451 | Fe:DFE_0461 | Fe:DFE_0462 | Fe:DFE_0463 | Fe:DFE_0464 | Fe:DFE_0465
  ##dplyr::mutate(`S_oxidationreduction_DsrAB` = 
  ##  case_when(((`dsrA` == 1) |
  ##            (`dsrB` == 1) |
  ##            (`Sulfur_cycling__dsrA__dsrA` == 1) |
  ##            (`Sulfur_cycling__dsrB__dsrB` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  ##dplyr::mutate(`S_oxidation_SoeABC` = 
  ##  case_when(((`soeA` == 1) |
  ##             (`soeB` == 1) |
  ##             (`soeC` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # SorAB	K05301 | K00386
  ##dplyr::mutate(`S_oxidation_SorAB` = 
  ##  case_when(((`sorA` == 1) |
  ##             (`sorB` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # Sqr	S:sqr_alignment | K17218
  ##dplyr::mutate(`S_oxidation_Sqr` = 
  ##  case_when(((`Sulfur_cycling_enzymes_(detailed)__sqr__sulfide_quinone_oxidoreductase_sqr` == 1) |
  ##             (`sqr` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # FccAB	K17230 | K17229
  ##dplyr::mutate(`S_oxidation_FccAB` = 
  ##  case_when(((`fccA` == 1) |
  ##             (`fccB` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # SoxXA	K17223 | K17222
  ##dplyr::mutate(`S_oxidation_SoxXA` = 
  ##  case_when(((`soxX` == 1) |
  ##             (`soxA` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # SoxYZ	S:SoxY | K17226 | S:SoxZ | K17227
  ##dplyr::mutate(`S_oxidation_SoxYZ` = 
  ##  case_when(((`Sulfur_cycling_enzymes_(detailed)__soxY__soxY` == 1) |
  ##             (`Sulfur_cycling_enzymes_(detailed)__soxZ__soxZ` == 1) |
  ##             (`soxY` == 1) |
  ##             (`soxZ` == 1)) ~ 1,
  ##        TRUE ~0)) %>%
  # SoxB	K17224
  ##dplyr::mutate(`S_oxidation_SoxB` = 
  ##    case_when(`soxB` == 1 ~ 1,
  ##          TRUE ~0)) %>%
  # SoxCD	K17225 | K22622
  ##dplyr::mutate(`S_oxidation_SoxCD` = 
  ##    case_when(((`soxC` == 1) |
  ##               (`soxD` == 1)) ~ 1,
  ##          TRUE ~0)) %>%
  # these are DRAM2 - for reference here  
  #dplyr::mutate(`S_oxidation` = 
  #  case_when(((`S_oxidation_SoeABC` == 1) |  # sulfite
  #             (`S_oxidation_SorAB` == 1) |   # sulfite
  #             (`S_oxidation_Sqr` == 1) |     # sulfide
  #             (`S_oxidation_FccAB` == 1) |   # sulfide
  #             (`S_oxidationreduction_DsrAB` == 1) |  # sulfur
  #             (`S_oxidation_SoxXA` == 1) |           # sulfur
  #             (`S_oxidation_SoxYZ` == 1) |           # sulfur
  #             (`S_oxidation_SoxB` == 1) |            # sulfur
  #             (`S_oxidation_SoxCD` == 1)) ~ 1,       # sulfur
  #        TRUE ~0)) %>%
  # PhsA	K08352
  # TtrA	K08357
  # this is how DRAM defines S reduction (such as respiratory)
  #dplyr::mutate(`S_reduction` = 
  #  case_when(((`S_oxidationreduction_DsrAB` == 1) |
  #             (`phsA` == 1) |
  #             (`ttrA` == 1)) ~ 1,
  #        TRUE ~0)) %>%
  # this is
  # Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:tetrathionate
  #dplyr::mutate(`S_tetrathionatereduction` = 
  #  case_when(((`ttrA` == 1) |
  #             (`ttrB_dsrO` == 1) |
  #             (`ttrC` == 1)) ~ 1,
  #        TRUE ~0)) %>%
  dplyr::select(id, everything())


write.table(bins2additionaltraits %>% as.data.frame, file.path(base, "bins2additionaltraits.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
write.table(bins2additionaltraits %>% as.data.frame, file.path(base, "bins2additionaltraits.txt"), sep = "\t", row.names = F, col.names = T, quote = F)

###################################
### trying to figure out TC cutoffs for Jaffe_rubisco hmms
## cutoffs seemed not to be clear
### read domtblout_dir for the outputs 
# read domtblout outputs (genome x hmm database)
domtblout_dir = file.path(base, "domtblout.out.jaffe_rubisco")
domtblout_files = list.files(domtblout_dir, full.names = T)
results_temp = parallel::mclapply(1:length(domtblout_files),
                   function(i) {
                      domtblout = microtrait:::read.domtblout(domtblout_files[i])
                      genes_detected_table = microtrait:::detect.genes.fromdomtblout(domtblout, cov_threshold = 80)
                      id = sub(".all_additional_hmms_v2.domtblout", "", basename(domtblout_files[i]))
                      cbind(id = id, genes_detected_table)
                    },
                   mc.cores = 1)
results = do.call("rbind", results_temp)
write.table(results %>% as.data.frame, file.path(base, "domtblout.out.jaffe_rubisco.xls"), sep = "\t", row.names = F, col.names = T, quote = F)


###########
dplyr::mutate(`` = 
  case_when(((`` == 1) |
             (`` == 1) |
             (`` == 1)) ~ 1,
        TRUE ~0)) %>%