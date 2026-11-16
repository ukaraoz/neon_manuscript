#envcols <- function() {
#  # updated after Nicola's recalculated indices on 112022
#  envcols = c("Site Name", "Vegetation Type", "Dry Soil Bulk Density", "Soil Water Content (vol/vol)", 
#  "Total Extractable Organic C (µg C per gram soil)", "Microbial Biomass C (µg C per gram soil)", 
#  "Microbial Biomass N (µg N per gram soil)", "Microbial Biomass C:N", "Total Extractable Nitrogen (µg N per gram soil)", 
#  "Extractable Nitrate (µg NO3-N per gram soil)", "Extractable Ammonium (µg NH4-N per gram soil)", 
#  "Dissolved Inorganic N (µg N per gram soil)", "Dissolved Organic Nitrogen (µg N per gram soil)", 
#  "DNA_Yield (ng per µl)", 
#  "Lidar_Elevation", "Lidar_FlowAcc_x5", "Lidar_FlowAcc_x9", "Lidar_SlopeDeg_x5", 
#  "Lidar_SlopeDeg_x9", "Lidar_Srad", 
#  "Lidar_TPI_x5", "Lidar_TPI_x9", 
#  "Lidar_UPslope_x5", "Lidar_UPslope_x9", 
#  "Lidar_chm_mosaic", "Spectr_LC_map", 
#  "TWI", "Lidar_TWI_x5", "Lidar_TWI_x9",
#  "NDWI", "Spectr_NDWI",
#  "Sensitivity", "average peak NDVI", "Spectr_NDVI", 
#  "Aspect", "Lidar_Aspect_x5", "Lidar_Aspect_x9",
#  "Lidar_Curv_x5", "Lidar_Curv_x9",
#  "C:N", "Spectr_CN",
#  "LMA (g/m2)", "Spectr_LMA",
#  "LWC (liquid water content, %)", "Spectr_LWC",
#  "pH", "Spectr_C", "TOC400 (organic C content)", 
#  "ROC (residual oxidizable C)", "TIC (inorganic C)", "TOC (total organic C)", "TC (total C)", 
#  "N", "Spectr_N_leaf",
#  "Spectr_NDNI", "Spectr_RENDVI",
#  "Plant Species", "Plant Fractional Cover", "Soil Cluster", "Watershed Functional Zone")
#  data_types = c(rep("categorical", 2), rep("numeric", 54), rep("categorical", 4))
#  result = data.frame(col = envcols, type = data_types)
#  result
#}
                                                               

select_traitsrulesgenes <- function() {
  ###########
  #### traits
  ###########
  denitrification_traits = 
    c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrite",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitric oxide",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrous oxide",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification to nitrogen")
  NH4_NO2_oxidation_traits = 
    c("Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation",
      "Resource Use:Chemotrophy:chemolithoautotrophy:nitrite oxidation")
  nitrogenfixation_traits = c("Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation")
  nitrogen_assimilation_traits = 
    c("Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation",
      "Resource Acquisition:Substrate assimilation:N compounds:assimilatory nitrate reduction",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to aspartate",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamate",
      "Resource Acquisition:Substrate assimilation:N compounds:ammonia assimilation to glutamine")  
  nitrogen_uptake_traits = 
    c("Resource Acquisition:Substrate uptake:N compound transport:amide transport",
      "Resource Acquisition:Substrate uptake:N compound transport:ammonium transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrate transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrite transport",
      "Resource Acquisition:Substrate uptake:N compound transport:nitrogen transport",
      "Resource Acquisition:Substrate uptake:N compound transport:urea transport",
      "Resource Acquisition:Substrate uptake:N compound transport:uric acid transport")
  nitrogen_traits = c(denitrification_traits, NH4_NO2_oxidation_traits, nitrogen_assimilation_traits, nitrogen_uptake_traits)

  methanemethanoloxidation_traits = 
    c("Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway",
      "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methanol oxidation pathway")
  acetoclasticmethanogenesis_traits = c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:acetoclastic methanogenesis")
  hydrogenotrophicmethanogenesis_traits = c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:hydrogenotrophic methanogenesis")
  methylotrophicmethanogenesis_traits = 
    c("Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanethiol",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from methanol",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from TMAO",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from monomethylamine",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from dimethylamine",
      "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:methylotrophic methanogenesis:from trimethylamine")
  fermentation_traits = 
    c("Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to acetone",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to lactate and ethanol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to alcohols", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to SCFAs",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to butylene glycol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to isobutanol", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of acetylene to acetate and ethanol")
  heterotrophic_traits = 
    c("Resource Acquisition:Substrate degradation:simple compound degradation:carbohydrate degradation:ED pathway", 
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
    "Resource Acquisition:Substrate degradation:simple compound degradation:phenol degradation:resorcinol degradation")
  ETC_traits = c("Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex I",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex II", 
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex III",
    "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:electron transport chain: ETC complex IV")
  
  sulfurcycle_traits = c("Resource Acquisition:Substrate uptake:S compound transport", 
                    "Resource Acquisition:Substrate assimilation:S compounds:assimilatory sulfate reduction", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfur", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfate", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:sulfite", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSO", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:DMSP", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:thiosulfate", 
                    "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:S as terminal electron acceptor:tetrathionate", 
                    "Resource Use:Chemotrophy:chemolithoautotrophy:sulfide oxidation", 
                    "Resource Use:Chemotrophy:chemolithoautotrophy:sulfur oxidation", 
                    "Resource Use:Chemotrophy:chemolithoautotrophy:sulfite oxidation", 
                    "Resource Use:Chemotrophy:chemolithoautotrophy:thiosulfate oxidation")
  select_traits = 
    c(denitrification_traits, 
      NH4_NO2_oxidation_traits, 
      nitrogenfixation_traits, 
      nitrogen_assimilation_traits, 
      nitrogen_uptake_traits, 
      methanemethanoloxidation_traits,
      hydrogenotrophicmethanogenesis_traits,
      acetoclasticmethanogenesis_traits,
      methylotrophicmethanogenesis_traits,
      fermentation_traits,
      heterotrophic_traits, 
      ETC_traits,
      sulfurcycle_traits
      )

  ###########
  #### rules
  ###########
  denitrification_rules = c("nitrite->nitricoxide_partial", "nitricoxide->nitrousoxide_partial", "nitrousoxide->dinitrogen")  
  NH4_NO2_oxidation_rules = c("pmoamoABC_or", "hydroxylamine->nitrite", "nitrite->nitrate_partial")
  nitrogenfixation_rules = c("dinitrogen->ammonia_partial")
  nitrogen_rules = c("narGHI_or", "napAB_or", "nirSK_or", "norBC_or", "norVW_or", "nosZ",
    "dinitrogen->ammonia_key", "pmoamoABC_or", "hydroxylamine->nitrite",
    "nirB", "nirD", "nrfA", "nrfH",
    "dissimilatory nitrite reduction_partial",
    "hzsA", "hzsB", "hzsC", "hdh",
    "glutamine to aspartate", "ammonia assimilation to glutamate-GDH", "ammonia assimilation to glutamate-GS_GOGAT", "ammonia assimilation to glutamine-GS",
    "amiS", "amt", "nrtA", "nrtB", "nrtC", "nrtD",
    "ptsP", "ptsO", "ntrEIIA", 
    "urtB", "urtD", "urtE", "urtA", "urtC",
    "utp", "pucJ")

  methanemethanoloxidation_rules = c("CH4->CH3OH", "CH3OH->CH2O")
  acetoclasticmethanogenesis_rules = c("acetyl-P<->acetate", "acetyl-P->acetyl-CoA", "acetyl-CoA+methylH4MPT->methylH4SPT+CO_partial", "methylCoM+CoB->CoM+CH4_or")
  hydrogenotrophicmethanogenesis_rules = c("MF+CO2->formylMF_or", "formylMF+H4MPT->MF+formylH4MPT", "formylH4MPT->methenylH4MPT", "methenylH4MPT->methyleneH4MPT", "methyleneH4MPT->methyl-H4SPT", "methylCoM+CoB->CoM+CH4_or")
  methylotrophicmethanogenesis_rules = c("methanethiol->methylCoM", "methanol->methylCoM_or", "TMAO->trimethylamine", "monomethylamine->methylCoM-direct_or", "dimethylamine->methylCoM", "trimethylamine->methylCoM", "methylCoM+CoB->CoM+CH4_or")
  fermentation_rules = c("acetoacetyl-CoA->acetone", "pyruvate->lactate and ethanol", "pyruvate->alcohols", "pyruvate->SCFAs", "pyruvate->butyleneglycol", "pyruvate->butanol", "acetylene->acetate", "acetylene->acetate+ethanol")
  heterotrophic_rules = c("glycolysis-ED_full", "glycolysis-EMP_full", "fructose degradation", "fucose degradation", "maltose degradation", "galactose degradation", "mannose degradation", "trehalose degradation", "galacturonate degradation", "glucuronate degradation", "glycerol degradation", "resorcinol degradation")
  ETC_rules = c("nuo_and", "succinate->fumarate_key", "cytochromecreductase_or", "cytochromeoubiquinol_and", "cytochromec_and", "cytochromeaa3600menaquinol_and", "cytochromeccbb3oxidase_and")

  # removed "ylnA"
  Scompoundtransport_rules = c("cys_full", "cys_partial", "ssu_full", "ssu_key")
  assimilatorysulfatereduction_rules = c("sulfite->sulfide-assimilatory_or")
  Sasterminalelectronacceptor__sulfur_rules = c("sreABC_and", "shyd_and")
  Sasterminalelectronacceptor__sulfate_rules = c("APS<->sulfite_and", "sulfate<->APS", "sulfite->sulfide-reduction")
  Sasterminalelectronacceptor__sulfite_rules = c("sulfite->sulfide-reduction")
  Sasterminalelectronacceptor__DMSO_rules = c("DMSO->DMS_and")
  Sasterminalelectronacceptor__DMSP_rules = c("DMSP->DMS")
  Sasterminalelectronacceptor__thiosulfate_rules = c("phsABC_and")
  Sasterminalelectronacceptor__tetrathionate_rules = c("ttrABC_and")
  sulfideoxidation_rules = c("sulfide->sulfur-oxidation")
  sulfuroxidation_rules = c("sulfur->sulfite-oxidation")
  sulfiteoxidation_rules = c("sulfite->sulfate-oxidation")
  thiosulfateoxidation_rules = c("thiosulfate->tetrathionate-oxidation")
  sulfurcycle_rules = c(Scompoundtransport_rules, assimilatorysulfatereduction_rules, 
                        Sasterminalelectronacceptor__sulfur_rules, Sasterminalelectronacceptor__sulfate_rules, Sasterminalelectronacceptor__sulfite_rules,
                        Sasterminalelectronacceptor__DMSO_rules, Sasterminalelectronacceptor__DMSP_rules, 
                        Sasterminalelectronacceptor__thiosulfate_rules, Sasterminalelectronacceptor__tetrathionate_rules,
                        sulfideoxidation_rules, sulfuroxidation_rules, sulfiteoxidation_rules, thiosulfateoxidation_rules)

  select_rules = c(denitrification_rules, NH4_NO2_oxidation_rules, nitrogenfixation_rules,
                   methanemethanoloxidation_rules, acetoclasticmethanogenesis_rules, hydrogenotrophicmethanogenesis_rules,
                   methylotrophicmethanogenesis_rules, fermentation_rules, heterotrophic_rules,
                   ETC_rules, sulfurcycle_rules)

  ###########
  #### genes
  ###########
  denitrification_genes = c("narG", "narH", "narI_dsrM", "napA", "napB", "nirS", "nirK", "norB", "norC", "norV", "norW", "nosZ")
  NH4_NO2_oxidation_genes = c("pmoA-amoA", "pmoB-amoB", "pmoC-amoC", "hao", "narG", "narH")
  nitrogenfixation_genes = c("nifD", "nifK", "nifH", "anfG", "vnfD", "vnfG", "vnfK", "vnfH")
  nitrogen_genes = c("narG", "narH", "narI_dsrM", "napA", "napB", "nirS", "nirK", "norB", "norC", "norV", "norW", "nosZ",
    "nifD", "nifK", "nifH", "anfG", "vnfD", "vnfG", "vnfK", "vnfH",
    "pmoA-amoA", "pmoB-amoB", "pmoC-amoC",
    "hao", 
    "nirB", "nirD", "nrfA", "nrfH",
    "hzsA", "hzsB", "hzsC", "hdh",
    "aspB", "aspC", "yhdR",
    "gudB", "gdh2", "gdhA_1", "gdhA_2", 
    "gltB", "gltD", "gltS1", "glnA",
    "amiS", "amt", "nrtA", "nrtB", "nrtC", "nrtD",
    "ptsP", "ptsO", "ntrEIIA", 
    "urtB", "urtD", "urtE", "urtA", "urtC",
    "utp", "pucJ")

  # (('R5P->RuBP') & ('RuBP+CO2->3PG'))
  CO2fixation__CalvinCycle_genes = c("prk", "rbcS", "rbcL")
  # (('malonyl-CoA->malonate semialdehyde') & ('acryloyl-CoA->propionyl-CoA'))
  # ('mcr' | 'asd1') & ('acr' | 'acr-hydt')
  # Dove et al: prpE||mcr||K15017 (==microtrait:asd1)
  # prpE (K01908) missing from microtrait_hmms
  ## very rare pathway - not detected in this set - removed acr-hydt which causes FPs
  ## ADD K01908 for scanning
  CO2fixation__3hydroxypropionatepathway_genes = c("Carbon_fixation__K01908__K01908", "mcr", "asd1", "acr", "acr-hydt")
  # ((('4-hydroxybutyryl-CoA->crotonoyl-CoA') & ('crotonoyl-CoA->3-hydroxybutyryl-CoA') & ('3-hydroxybutyryl-CoA->acetoacetyl-CoA') & ('acetoacetyl-CoA->acetyl-CoA'))
  # | (('succinyl-CoA->succinate semialdehyde') & ('succinate semialdehyde->4-hydroxybutyrate') & ('acetyl-CoA+HCO3->malonyl-CoA') & ('acryloyl-CoA->propionyl-CoA')))
  # ('abfD') & ('cch-hbcd') & ('atoB') | ('asd1' | 'asd2') & ('ssadh') & 
  # ('bccP' | 'accC' | 'accA' | 'accD' | 'pcc1' | 'pcc2' | 'pcc3' | 'pcc4' | 'pcc5' | 'pcc6')
  # ('acr' | 'acr-hydt')
  ## 4hbl_arch, 4hbl1, 4hbl2, 4hbl3 NOT in current rule-including them here
  ## 4hbl_arch isn't in the final list of hmms
  # Dove et al: 3HP/4HB::: K14466||4hbl||K18861||E6.2.1.56||abfD
  # 6.2.1.56 (archaeal variant-is missing from microtrait final cut)
  # 6.2.1.56 is K18593 = 4hbl_arch
  # === 4hbl3|4hbl|4hbl1|abfD
  CO2fixation__3hydroxypropionate4hydroxybutyrate_genes = c("4hbl1", "4hbl2", "4hbl3", "Carbon_fixation__4hbl_arch__K18593", "abfD", "cch-hbcd", "atoB", "asd1", "asd2", "ssadh", "bccP", "accC", "accA", "accD", "pcc1", "pcc2", "pcc3", "pcc4", "pcc5", "pcc6", "acr", "acr-hydt")
  # (('pyruvate<->acetyl-CoA+CO2_or') & ('PEP+HCO3->oxaloacetate'))
  # ('porA' | 'porB' | 'porD' | 'porG') & ('ppc')
  # UPDATE this rule: picks up bacteria - archaea expected
  # UPDATE TO: (`4hbl1==1` | `4hbl2==1` | `4hbl3==1`)
  # also include here 4hbl3, 4hbl1, 4hbl2 - they are in METABOLIC C-fixation
  CO2fixation__dicarboxylatehydroxybutyrate_genes = c("porA", "porB", "porD", "porG", "ppc", "4hbl1", "4hbl2", "4hbl3")
  # Wood-Ljungdal
  # (('CO2->formate_or') & ('CO2->CO'))
  # ('fdh.NADP+A' | 'fdh.NADP+B') & ('cooF' | 'cooS')
  # UPDATE this rule: ((`cooS`==1 & `acsB`==1) | ((`cdhA`==1 | `cdhB`==1 | `cdhC`==1) & (`acsC`==1 | `acsD`==1)))
  # this is what is stated but doesn't describe the data well:
  # Bacterial Type (WL-I): Key identifiers for acetogens include cooS and acsB
  # Archaeal Type (WL-II): Key identifiers for methanogens include cdhA cdhB] and ACS [cdhC, acsD, acsC].
  CO2fixation__reductiveacetylCoA_genes = c("cooS", "acsB", "cooF", "cdhA", "cdhB", "cdhC", "acsD", "acsC", "fdh.NADP+A", "fdh.NADP+B")
  # ('citrate->oxaloacetate+acetyl-CoA_or')
  # ('aclA' | 'aclB')
  # UPDATE TO?: (`aclA`==1 | `aclB` ==1) | (`oforA`==1 & `oforB`==1 & `oforC`==1 & `oforD`==1 & `porA`==1 & `porB`==1 & `porD`==1 & `porG`==1)
  CO2fixation__reductivecitricacid_genes = c("aclA", "aclB", "oforA", "oforB", "oforC", "oforD", "por", "porA", "porB", "porD", "porG")
  # ('ethanolamine-utilization_and' | 'CO2concentratingmechanism_or')
  # ('eutK' & 'eutL' & 'eutM' & 'eutN' & 'eutS') | ('ccmK' | 'ccmL' | 'ccmM' | 'ccmN' | 'ccmO')
  # UPDATE: REMOVE ethanolamine-utilization_and from the rule for carboxysome
  CO2fixation__carboxysome_genes = c("eutK", "eutL", "eutM", "eutN", "eutS", "ccmK", "ccmL", "ccmM", "ccmN", "ccmO")
  CO2fixation_genes = c(CO2fixation__CalvinCycle_genes, CO2fixation__3hydroxypropionatepathway_genes,
                        CO2fixation__3hydroxypropionate4hydroxybutyrate_genes, CO2fixation__dicarboxylatehydroxybutyrate_genes,
                        CO2fixation__reductiveacetylCoA_genes, CO2fixation__reductivecitricacid_genes,
                        CO2fixation__carboxysome_genes)

  methaneoxidation_genes = c("mmoX", "mmoY", "mmoZ", "mmoC", "mmoD", "pmoA-amoA", "pmoB-amoB", "pmoC-amoC")
  methanoloxidation_genes = c("mxaF", "mxaJ", "mxaG", "mxaI", "mxaA", "mxaC", "mxaD", "mxaK", "mxaL", "xoxF")
  methanogenesislowerbranch_genes = c("tmtrA", "tmtrB", "tmtrC", "tmtrD", "tmtrE", "tmtrF", "tmtrG", "tmtrH", "mcrA", "mcrB", "mcrG", "mcr2", "mcrC", "mcrD")
  methanogenesisacetoclastic_genes = c("ackA", "pta1", "pta2", "cdhC", "acsC", "acsD")
  methanogenesishydrogenotrophic_genes = c("fwdA", "fwdB", "fwdC", "fwdD", "fwdF", "fwdH", "fwdG", "fwdE", "ftr", "mtdch", "hmd", "mer")
  methanogenesismethylotrophic_genes = c("mmtsA", "mtaB", "mtaC", "torA", "torZ", "torC", "torY", "mtbA", "mtmB", "mtmC", "mtbA", "mtbB", "mtbC", "mtbA", "mttB", "mttC")
  ETCI_genes = c("nuoA", "nuoB", "nuoBCD", "nuoC", "nuoCD", "nuoD", "nuoE", "nuoF", "nuoG", "nuoH", "nuoI", "nuoJ", "nuoK", "nuoL", "nuoLM", "nuoM", "nuoN")
  ETCII_genes = c("sdhA", "sdhB", "sdhC", "sdhD", "frdA", "frdB", "frdC", "frdD", "sdhD_arch1", "sdhD_arch2")
  ETCIII_genes = c("qcrA", "fbcH", "petB_2", "petB_1", "qcrB")
  ETCIV_genes = c("cyoA", "cyoB", "cyoC", "coxA", "coxB", "coxC", "qoxA", "qoxB", "qoxC", "ccoN", "ccoO", "ccoP")
  
  # "ylnA"
  Scompoundtransport_genes = c("sbp", "cysU", "cysA", "cysW", "cysP", "ssuB", "ssuC", "ssuA")
  assimilatorysulfatereduction_genes = c("cysI", "cysJ", "sir")
  Sasterminalelectronacceptor__sulfur_genes = c("sreA", "sreB", "sreC", "hydG", "hydB_4")
  Sasterminalelectronacceptor__sulfate_genes = c("aprA", "Sulfur_cycling__aprA__aprA",
                                                 "aprB", "sat", "Sulfur_cycling__sat__K00958",
                                                 "dsrA", "dsrB", "dsrD", "dsrE", "dsrF", "dsrH", 
                                                 "asrA", "Sulfur_cycling__asrA__asrA", 
                                                 "asrB", "Sulfur_cycling__asrB__asrB",
                                                 "asrC", "Sulfur_cycling__asrC__asrC", 
                                                 "mccA")
  Sasterminalelectronacceptor__sulfite_genes = c("dsrA", "Sulfur_cycling__dsrA__dsrA", "dsrB", "Sulfur_cycling__dsrB__dsrB", "dsrD", "Sulfur_cycling__dsrD__dsrD", "dsrE", "dsrF", "dsrH", 
                                                 "asrA", "Sulfur_cycling__asrA__asrA", 
                                                 "asrB", "Sulfur_cycling__asrB__asrB",
                                                 "asrC", "Sulfur_cycling__asrC__asrC", 
                                                 "mccA")
  Sasterminalelectronacceptor__DMSO_genes = c("dmsA", "dmsB", "dmsC")
  Sasterminalelectronacceptor__DMSP_genes = c("dddL")
  Sasterminalelectronacceptor__thiosulfate_genes = c("phsA", "phsB", "phsC")
  Sasterminalelectronacceptor__tetrathionate_genes = c("ttrA", "ttrB_dsrO", "ttrC")
  sulfideoxidation_genes = c("fccA", "fccB", "sqr")
  sulfuroxidation_genes = c("dsrA", "Sulfur_cycling__dsrA__dsrA", "dsrB", "Sulfur_cycling__dsrB__dsrB", "dsrE", "dsrF", "dsrH", "dsrD", "Sulfur_cycling__dsrD__dsrD")
  sulfiteoxidation_genes = c("aprA", "aprB", "sat", "sorA", "sorB", "soeA", "soeB", "soeC")
  thiosulfateoxidation_genes = c("doxA", "doxD", "tsdA")
  sulfur_detailed = c("Sulfur_cycling_enzymes_(detailed)__fccB__K17229", "Sulfur_cycling_enzymes_(detailed)__sqr__sulfide_quinone_oxidoreductase_sqr", "Sulfur_cycling_enzymes_(detailed)__dsrC__dsrC", "Sulfur_cycling_enzymes_(detailed)__dsrE__dsrE", "Sulfur_cycling_enzymes_(detailed)__dsrF__dsrF", "Sulfur_cycling_enzymes_(detailed)__dsrH__dsrH", "Sulfur_cycling_enzymes_(detailed)__dsrJ__dsrJ", "Sulfur_cycling_enzymes_(detailed)__dsrK__dsrK", "Sulfur_cycling_enzymes_(detailed)__dsrM__dsrM", "Sulfur_cycling_enzymes_(detailed)__dsrO__dsrO", "Sulfur_cycling_enzymes_(detailed)__dsrP__dsrP", "Sulfur_cycling_enzymes_(detailed)__dsrR__dsrR", "Sulfur_cycling_enzymes_(detailed)__dsrS__dsrS", "Sulfur_cycling_enzymes_(detailed)__dsrT__dsrT", "Sulfur_cycling_enzymes_(detailed)__sdo__sulfur_dioxygenase_sdo", "Sulfur_cycling_enzymes_(detailed)__sor__K16952", "Sulfur_cycling_enzymes_(detailed)__sreA__K17219", "Sulfur_cycling_enzymes_(detailed)__sreB__K17220", "Sulfur_cycling_enzymes_(detailed)__sreC__K17221", "Sulfur_cycling_enzymes_(detailed)__soxA__soxA", "Sulfur_cycling_enzymes_(detailed)__soxB__soxB", "Sulfur_cycling_enzymes_(detailed)__soxC__soxC", "Sulfur_cycling_enzymes_(detailed)__soxD__soxD", "Sulfur_cycling_enzymes_(detailed)__soxX__soxX", "Sulfur_cycling_enzymes_(detailed)__soxY__soxY", "Sulfur_cycling_enzymes_(detailed)__soxYZ__soxYZ_like_carrier", "Sulfur_cycling_enzymes_(detailed)__soxZ__soxZ", "Sulfur_cycling_enzymes_(detailed)__aprB__aprB", "Sulfur_cycling_enzymes_(detailed)__phsA__thiosulfate_reductase_phsA", "Sulfur_cycling_enzymes_(detailed)__cysD__K00957", "Sulfur_cycling_enzymes_(detailed)__cysN__K00956", "Sulfur_cycling_enzymes_(detailed)__cysC__K00860", "Sulfur_cycling_enzymes_(detailed)__Assimilatory_sulfur_metabolism|_APS_(Adenosine_5'-phosphosulfate)_<->_PAPS_(3'-Phosphoadenosine_5'-phosphosulfate)__cysNC__K00955", "Sulfur_cycling_enzymes_(detailed)__cysH__K00390", "Sulfur_cycling_enzymes_(detailed)__cysJ__K00380", "Sulfur_cycling_enzymes_(detailed)__sfnG__K17228", "Sulfur_cycling_enzymes_(detailed)__msuD__PF00296", "Sulfur_cycling_enzymes_(detailed)__DMSO_metabolism_|_DMSO_(Dimethyl_sulfoxide)_<->_DMS_(Dimethyl_sulfide)__dsoA__PF06099", "Sulfur_cycling_enzymes_(detailed)__DMSO_metabolism_|_DMSO_(Dimethyl_sulfoxide)_<->_DMS_(Dimethyl_sulfide)__dsoB__PF02332", "Sulfur_cycling_enzymes_(detailed)__ddhA__K16964", "Sulfur_cycling_enzymes_(detailed)__dmsA__K07306", "Sulfur_cycling_enzymes_(detailed)__dmoA__K16967", "Sulfur_cycling_enzymes_(detailed)__dmoB__PF01613", "Sulfur_cycling_enzymes_(detailed)__mddA__K21310", "Sulfur_cycling_enzymes_(detailed)__tauD__K03119", "Sulfur_cycling_enzymes_(detailed)__ssuD__K04091", "Sulfur_cycling_enzymes_(detailed)__msmA__K16968", "Sulfur_cycling_enzymes_(detailed)__metB__K01739", "Sulfur_cycling_enzymes_(detailed)__metY__K01740", "Sulfur_cycling_enzymes_(detailed)__msrC__K08968", "Sulfur_cycling_enzymes_(detailed)__metH__K00548", "Sulfur_cycling_enzymes_(detailed)__metE__K00549", "Sulfur_cycling_enzymes_(detailed)__ahcY__K01251", "Sulfur_cycling_enzymes_(detailed)__luxS__K07173", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Cysteine_->_Sulfide__cysK__K01738", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Cysteine_->_Sulfide__cysM__K12339", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Cysteine_->_Sulfide__malY__K14155", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Cysteine_->_Sulfide__dcyD__K05396", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Cysteine_->_Sulfide__metC__K01760", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Methionine_->_Methanethiol__megL__PF01053", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_Methionine_->_SAMe_(S-adenosyl-L-methionine)__metK__K00789", "Sulfur_cycling_enzymes_(detailed)__Sulfur-related_amino_acid_metabolism_|_SAMe_(S-adenosyl-L-methionine)_->_SAH_(S-adenosyl-L-homocysteine)__dcm__K00558")

  sulfurcycle_genes = c(Scompoundtransport_genes, assimilatorysulfatereduction_genes, 
                        Sasterminalelectronacceptor__sulfur_genes,Sasterminalelectronacceptor__sulfate_genes, Sasterminalelectronacceptor__sulfite_genes, 
                        Sasterminalelectronacceptor__DMSO_genes, Sasterminalelectronacceptor__DMSP_genes,
                        Sasterminalelectronacceptor__thiosulfate_genes, Sasterminalelectronacceptor__tetrathionate_genes,
                        sulfideoxidation_genes, sulfuroxidation_genes, sulfiteoxidation_genes, thiosulfateoxidation_genes,
                        sulfur_detailed)

  misc_metal_genes = c("Halogenated_compound_utilization__E3.8.1.2__K01560","Halogenated_compound_utilization__pcpC__K15241","Halogenated_compound_utilization__cprA__K21566","Halogenated_compound_utilization__pceA__K21647","Perchlorate_reduction__pcrA__TIGR03479","Perchlorate_reduction__pcrB__TIGR03478","Chlorite_reduction__cld__K09162","As_cycling__arrA__arrA","As_cycling__arsC_(grx)__arsC_glut","As_cycling__arsC_(trx)__arsC_thio","As_cycling__arxA__arxA","As_cycling__aioA__aioA","As_cycling__arsM__arsM","Selenate_reduction__ygfM__K12529","Selenate_reduction__xdhD__K12528","Selenate_reduction__YgfK__K12527","Nitrile_hydration__nthA__K01721","Nitrile_hydration__nthB__K20807","Iron_cycling__Cyc1__Cyc1","Iron_cycling__Cyc2_repCluster1__Cyc2_repCluster1","Iron_cycling__Cyc2_repCluster2__Cyc2_repCluster2","Iron_cycling__Cyc2_repCluster3__Cyc2_repCluster3","Iron_cycling__FoxA__FoxA","Iron_cycling__FoxB__FoxB","Iron_cycling__FoxC__FoxC","Iron_cycling__FoxE__FoxE","Iron_cycling__FoxY__FoxY","Iron_cycling__FoxZ__FoxZ","Iron_cycling__MtoA__MtoA","Iron_cycling__sulfocyanin__sulfocyanin","Iron_cycling__MtrA__MtrA","Iron_cycling__MtrB_TIGR03509__MtrB_TIGR03509","Iron_cycling__MtrC_TIGR03507__MtrC_TIGR03507","Iron_cycling__CymA__CymA","Iron_cycling__OmcF__OmcF","Iron_cycling__OmcS__OmcS","Iron_cycling__OmcZ__OmcZ","Iron_cycling__FmnA__FmnA","Iron_cycling__DmkA__DmkA","Iron_cycling__FmnB__FmnB","Iron_cycling__PplA__PplA","Iron_cycling__Ndh2__Ndh2","Iron_cycling__EetA__EetA","Iron_cycling__EetB__EetB","Iron_cycling__DmkB__DmkB","Iron_cycling__DFE_0448__DFE_0448","Iron_cycling__DFE_0449__DFE_0449","Iron_cycling__DFE_0450__DFE_0450","Iron_cycling__DFE_0451__DFE_0451","Iron_cycling__DFE_0461__DFE_0461","Iron_cycling__DFE_0462__DFE_0462","Iron_cycling__DFE_0463__DFE_0463","Iron_cycling__DFE_0464__DFE_0464","Iron_cycling__DFE_0465__DFE_0465")

  select_genes = c(denitrification_genes, NH4_NO2_oxidation_genes, nitrogenfixation_genes, 
                   methaneoxidation_genes, methanoloxidation_genes,
                   methanogenesislowerbranch_genes, methanogenesisacetoclastic_genes, 
                   methanogenesishydrogenotrophic_genes, methanogenesismethylotrophic_genes,
                   ETCI_genes, ETCII_genes, ETCIII_genes, ETCIV_genes,
                   sulfurcycle_genes)
  results = list(denitrification_traits = denitrification_traits,
                 NH4_NO2_oxidation_traits = NH4_NO2_oxidation_traits,
                 nitrogenfixation_traits = nitrogenfixation_traits,
                 nitrogen_assimilation_traits = nitrogen_assimilation_traits, 
                 nitrogen_uptake_traits = nitrogen_uptake_traits, 
                 nitrogen_traits = nitrogen_traits,
                 methanemethanoloxidation_traits = methanemethanoloxidation_traits,
                 hydrogenotrophicmethanogenesis_traits = hydrogenotrophicmethanogenesis_traits,
                 acetoclasticmethanogenesis_traits = acetoclasticmethanogenesis_traits,
                 methylotrophicmethanogenesis_traits = methylotrophicmethanogenesis_traits,
                 fermentation_traits = fermentation_traits,
                 heterotrophic_traits = heterotrophic_traits,
                 ETC_traits = ETC_traits,
                 sulfurcycle_traits = sulfurcycle_traits,
                 denitrification_rules = denitrification_rules,
                 NH4_NO2_oxidation_rules = NH4_NO2_oxidation_rules,
                 nitrogenfixation_rules = nitrogenfixation_rules,
                 nitrogen_rules = nitrogen_rules,
                 methanemethanoloxidation_rules = methanemethanoloxidation_rules,
                 acetoclasticmethanogenesis_rules = acetoclasticmethanogenesis_rules,
                 hydrogenotrophicmethanogenesis_rules = hydrogenotrophicmethanogenesis_rules,
                 methylotrophicmethanogenesis_rules = methylotrophicmethanogenesis_rules,
                 fermentation_rules = fermentation_rules,
                 heterotrophic_rules = heterotrophic_rules,
                 ETC_rules = ETC_rules,
                 Scompoundtransport_rules = Scompoundtransport_rules,
                 assimilatorysulfatereduction_rules = assimilatorysulfatereduction_rules,
                 Sasterminalelectronacceptor__sulfur_rules = Sasterminalelectronacceptor__sulfur_rules,
                 Sasterminalelectronacceptor__sulfate_rules = Sasterminalelectronacceptor__sulfate_rules,
                 Sasterminalelectronacceptor__sulfite_rules = Sasterminalelectronacceptor__sulfite_rules,
                 Sasterminalelectronacceptor__DMSO_rules = Sasterminalelectronacceptor__DMSO_rules,
                 Sasterminalelectronacceptor__DMSP_rules = Sasterminalelectronacceptor__DMSP_rules, 
                 Sasterminalelectronacceptor__thiosulfate_rules = Sasterminalelectronacceptor__thiosulfate_rules,
                 Sasterminalelectronacceptor__tetrathionate_rules = Sasterminalelectronacceptor__tetrathionate_rules,
                 sulfideoxidation_rules = sulfideoxidation_rules,
                 sulfuroxidation_rules = sulfuroxidation_rules,
                 sulfiteoxidation_rules = sulfiteoxidation_rules,
                 thiosulfateoxidation_rules = thiosulfateoxidation_rules,
                 sulfurcycle_rules = sulfurcycle_rules,
                 CO2fixation__CalvinCycle_genes = CO2fixation__CalvinCycle_genes,
                 CO2fixation__3hydroxypropionatepathway_genes = CO2fixation__3hydroxypropionatepathway_genes,
                 CO2fixation__3hydroxypropionate4hydroxybutyrate_genes = CO2fixation__3hydroxypropionate4hydroxybutyrate_genes,
                 CO2fixation__dicarboxylatehydroxybutyrate_genes = CO2fixation__dicarboxylatehydroxybutyrate_genes,
                 CO2fixation__reductiveacetylCoA_genes = CO2fixation__reductiveacetylCoA_genes,
                 CO2fixation__reductivecitricacid_genes = CO2fixation__reductivecitricacid_genes,
                 CO2fixation__carboxysome_genes = CO2fixation__carboxysome_genes,
                 CO2fixation_genes = CO2fixation_genes,
                 denitrification_genes = denitrification_genes,
                 NH4_NO2_oxidation_genes = NH4_NO2_oxidation_genes,
                 nitrogenfixation_genes = nitrogenfixation_genes,
                 nitrogen_genes = nitrogen_genes,
                 methaneoxidation_genes = methaneoxidation_genes,
                 methanoloxidation_genes = methanoloxidation_genes,
                 methanogenesislowerbranch_genes = methanogenesislowerbranch_genes,
                 methanogenesisacetoclastic_genes = methanogenesisacetoclastic_genes,
                 methanogenesishydrogenotrophic_genes = methanogenesishydrogenotrophic_genes,
                 methanogenesismethylotrophic_genes = methanogenesismethylotrophic_genes,
                 ETCI_genes = ETCI_genes,
                 ETCII_genes = ETCII_genes,
                 ETCIII_genes = ETCIII_genes,
                 ETCIV_genes = ETCIV_genes,
                 Scompoundtransport_genes = Scompoundtransport_genes,
                 assimilatorysulfatereduction_genes = assimilatorysulfatereduction_genes,
                 Sasterminalelectronacceptor__sulfur_genes =  Sasterminalelectronacceptor__sulfur_genes,
                 Sasterminalelectronacceptor__sulfate_genes = Sasterminalelectronacceptor__sulfate_genes,
                 Sasterminalelectronacceptor__sulfite_genes = Sasterminalelectronacceptor__sulfite_genes, 
                 Sasterminalelectronacceptor__DMSO_genes =  Sasterminalelectronacceptor__DMSO_genes,
                 Sasterminalelectronacceptor__DMSP_genes = Sasterminalelectronacceptor__DMSP_genes,
                 Sasterminalelectronacceptor__thiosulfate_genes = Sasterminalelectronacceptor__thiosulfate_genes,
                 Sasterminalelectronacceptor__tetrathionate_genes = Sasterminalelectronacceptor__tetrathionate_genes,
                 sulfideoxidation_genes = sulfideoxidation_genes,
                 sulfuroxidation_genes =  sulfuroxidation_genes,
                 sulfiteoxidation_genes = sulfiteoxidation_genes,
                 thiosulfateoxidation_genes = thiosulfateoxidation_genes,
                 sulfurcycle_genes = sulfurcycle_genes,
                 misc_metal_genes = misc_metal_genes,
                 select_traits = select_traits, 
                 select_rules = select_rules, 
                 select_genes = select_genes)
  results
}