### Trait definitions (rules) used by 03_hmmhits2traits.R and 04_build_trait_matrix.R.
### Transcribed from scripts/hmmhits2traits.R and scripts/prepare_analysis_inputs_traits.R (all-binning run); same
### trait names (including existing typos, e.g. "Hemicullulose", the doubled "Resource Use:Amino acid utilization:"),
### same genes, same order. See lib.R for rule(), any_hit(), all_hit(), has().
### Column names: additional HMM hits use the 'column_header' names of reference/additional_hmms_info.tsv; microtrait
### HMMs use microtrait's names (e.g. nifH).

# ======================================================================================================================
# 1. Traits from the additional HMMs (step 3). Input: genome x additional-HMM hit counts.
# ======================================================================================================================
SB = "Stress Tolerance:General:Storage compound biosynthesis:"
SD = "Resource Use:Storage compound degradation:"
AA = "Resource Use:Amino acid utilization:"
CC = "Resource Use:Complex carbon degradation:"
SUB = "Resource Acquisition:Substrate degradation:"
FE = "Resource Use:Chemotrophy:chemolithoautotrophy:iron "
C1 = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:"
TRE = c("trehalose_biosynthesis:TPS-TPP__otsA__K00697", "trehalose_biosynthesis:TPS-TPP__otsB__K01087",
        "trehalose_biosynthesis:TreY-TreZ__treY__K06044", "trehalose_biosynthesis:TreY-TreZ__treZ__K01236",
        "Complex_carbon_degradation__alpha-amylase__K05343", "trehalose_biosynthesis:TreP__treP__K05342",
        "trehalose_biosynthesis:TreT__treT__K13057")
GLGC = c("glycogen_biosynthesis:glgC_pathway:alpha-D-Glucose_1-phosphate->ADP_glucose__glgC__K00975",
         "glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_1__K00703",
         "glycogen_biosynthesis:glgC_pathway:ADP_glucose->amylose__glgA_2__K20812",
         "glycogen_biosynthesis:glgC_pathway:amylose->glycogen__glgB__K00700",
         "glycogen_biosynthesis:glgC_pathway:amylose->glycogen__K16149__K16149")
HALO = paste0("Resource Use:Halogenated compounds breakdown:", c("ethylene dichloride breakdown", "tetrachlorohydroquinone breakdown",
              "chlorinated phenol breakdown", "tetrachloroethene breakdown"))
AMS = "Small_Molecule_Metabolism_/_Ammonia_Scavenging"

additional_trait_rules = list(
  # storage compounds: biosynthesis
  rule(paste0(SB, "TAG"), any_hit("TAG_biosynthesis:wax_ester__wax_dgat__K00635")),
  rule(paste0(SB, "PHA/PHB"), any_hit(c("PHA_biosynthesis:(R)-3-Hydroxybutanoyl-CoA->PHB__phaC__K03821",
                                         "PHA_biosynthesis:(R)-3-Hydroxybutanoyl-CoA->PHB__phaE__K22881"))),
  rule(paste0(SB, "trehalose-TPS-TPP"), any_hit(TRE[1:2])),
  rule(paste0(SB, "trehalose-TreY-TreZ"), any_hit(TRE[3:4])),
  rule(paste0(SB, "trehalose-treS"), any_hit(TRE[5])),
  rule(paste0(SB, "trehalose-treP"), any_hit(TRE[6])),
  rule(paste0(SB, "trehalose-treT"), any_hit(TRE[7])),
  rule(paste0(SB, "trehalose"), any_hit(TRE)),
  rule(paste0(SB, "glycogen-glgC pathway"), any_hit(GLGC)),
  rule(paste0(SB, "glycogen-glgE pathway"), any_hit("glycogen_biosynthesis:glgE_pathway__glgE__K16147")),
  rule(paste0(SB, "glycogen"), any_hit(c(GLGC, "glycogen_biosynthesis:glgE_pathway__glgE__K16147"))),
  rule(paste0(SB, "polyphosphate"), any_hit(c("polyphosphate_biosynthesis__ppk1__K00937", "polyphosphate_biosynthesis__ppk2__K22468"))),
  rule(paste0(SB, "cyanophycin"), any_hit("cyanophycin_biosynthesis__cphA__K03802")),
  # storage compounds: degradation
  rule(paste0(SD, "TAG"), any_hit(c("lipase__lip__K01046", "lipase__MGLL__K01054"))),
  rule(paste0(SD, "PHA/PHB"), any_hit("PHA_degradation:PHB->(R)-3-((R)-3-Hydroxybutanoyloxy)butanoate__phaZ__K05973")),
  rule(paste0(SD, "trehalose"), any_hit(c("trehalose_degradation:trehalose->glucose__treA_treF_treH__K01194",
                                          "trehalose_degradation:trehalose->glucose__E3.2.1.28__K22934"))),
  rule(paste0(SD, "glycogen"), any_hit(c("glycogen degradation:glgP__K00688", "glycogen degradation:K16153", "glycogen degradation:glgX__K02438"))),
  rule(paste0(SD, "polyphosphate"), any_hit("polyphosphate_degradation__ppx_gppA__K01524")),
  rule(paste0(SD, "cyanophycin"), any_hit("cyanophycin_degradation__cphB__K13282")),
  # salvage pathways
  rule("Resource Use:Salvage pathways:Purine salvage", any_hit(c("purine_salvage:_adenine:_AMP<>adenine__apt__K00759",
       "purine_salvage:_guanine:_guanine->GMP__hpt__K00760", "purine_salvage:_guanine:_guanine->GMP__tilS_hprT__K15780"))),
  rule("Resource Use:Salvage pathways:Pyrimidine salvage", any_hit("pyrimidine salvage:uracil + PRPP -> UMP + pyrophosphate__upp__K00761")),
  rule("Resource Use:Salvage pathways:Methionine salvage", any_hit(paste0("methionine_degradation__", c("mtnN__K01243", "mtnK__K00899",
       "mtnA__K08963", "mtnB__K08964", "mtnC__K09880", "mtnW__K08965", "mtnX__K08966", "mtnD__K08967", "mtnE__K08969")))),
  rule("Resource Use:Salvage pathways:ATP-dependent Lon protease", any_hit(c("protein_recycling:lon__lon__K01338",
       "protein_recycling:lon__lonB__K04076", "protein_recycling:lon__lonH__K04770", "protein_recycling:lon__K07177__K07177"))),
  # lipid metabolism
  rule("Resource Use:Lipid metabolism:lipases", any_hit(paste0("lipase__", c("lip__K01046", "PLA2G__K01047", "pldB__K01048",
       "MGLL__K01054", "pldA__K01058", "plc__K01114", "PLD1_2__K01115", "capV__K06900", "K06999__K06999", "apeE__K12686",
       "NAPEPLD__K13985", "lipV__K19311", "LMF1__K23555", "cut6__K27360")))),
  rule("Resource Use:Lipid metabolism:esterases", any_hit(c("esterase__yvaK__K03928", "esterase__estD__K24085"))),
  # amino acid utilization
  rule(paste0(AA, "4-aminobutyrate aminotransferase and related aminotransferases"),
       any_hit(paste0("Amino_acid_utilization__4-aminobutyrate_aminotransferase_and_related_aminotransferases__", c("K00823", "K07250", "K13524", "K14268", "K03918")))),
  rule(paste0(AA, AA, "Ornithine/acetylornithine aminotransferase"),
       any_hit(paste0("Amino_acid_utilization__ornithine/acetylornithine_aminotransferase__", c("K00819", "K00821", "K05830", "K00840")))),
  rule(paste0(AA, "Branched chain amino acid aminotransferase"),
       any_hit(paste0("Amino_acid_utilization__branched-chain_amino_acid_aminotransferase/4-amino-4-deoxychorismate_lyase__", c("K00826", "K02619", "K03342")))),
  rule(paste0(AA, "Aspartate/tyrosine/aromatic aminotransferase"),
       any_hit(paste0("Amino_acid_utilization__aspartate/tyrosine/aromatic_aminotransferase__", c("K00812", "K00813", "K11358", "K00832")))),
  rule(paste0(AA, "class I and II aminotransferase"), any_hit("Amino_acid_utilization__aminotransferase_class_I_and_II__K05825")),
  rule(paste0(AA, "Histidinol phosphate/aromatic aminotransferase"), any_hit("Amino_acid_utilization__histidinol-phosphate/aromatic_aminotransferase__K00817")),
  rule(paste0(AA, "Serine-pyruvate/archaeal aspartate aminotransferase"),
       any_hit("Amino_acid_utilization__serine-pyruvate_aminotransferase/archaeal_aspartate_aminotransferase__K00830")),
  rule(paste0(AA, "Phosphoserine aminotransferase"), any_hit("Amino_acid_utilization__phosphoserine_aminotransferase__K00831")),
  # fatty acids, aromatics, complex carbon
  rule("Resource Use:Fatty acid degradation", any_hit(paste0("Fatty_acid_degradation__acyl-CoA_dehydrogenase__", c("K00255", "K06445", "K06446")))),
  rule("Resource Use:Aromatics degradation", any_hit(paste0("Aromatics_degradation__", c("catA__K03381", "ubiX__K03186", "bsdC__K01612",
       "bcrC__K04112", "bcrB__K04113", "bcrA__K04114", "bcrD__K04115")))),
  rule(paste0(CC, "Cellulose degrading"), any_hit(paste0("Complex_carbon_degradation__", c("cellobiosidase__K19668", "cellulase__K01179",
       "cellulase__K20542", "beta-glucosidase__K01188", "beta-glucosidase__K05349", "beta-glucosidase__K05350")))),
  rule(paste0(CC, "Hemicullulose debranching"), any_hit(paste0("Complex_carbon_degradation__", c("arabinosidase__K01209",
       "arabinosidase__K15921", "beta-glucuronidase__K01195", "alpha-L-rhamnosidase__K05989")))),
  rule(paste0(CC, "Endohemicellulases"), any_hit(paste0("Complex_carbon_degradation__", c("mannan_endo-1,4-beta-mannosidase__K01218",
       "mannan_endo-1,4-beta-mannosidase__K19355", "alpha-D-xyloside_xylohydrolase__K01811")))),
  rule(paste0(CC, "Amylolytic enzymes"), any_hit(paste0("Complex_carbon_degradation__", c("alpha-amylase__K01176", "alpha-amylase__K05343",
       "alpha-amylase__K07405", "glucoamylase__K01178", "pullulanase__K01200", "isoamylase__K01214")))),
  rule(paste0(CC, "Chitin degrading"), any_hit(paste0("Complex_carbon_degradation__", c("chitiniase__K01183", "chitiniase__K13381",
       "hexosaminidase__K01207", "hexosaminidase__K12373", "hexosaminidase__K14459")))),
  rule(paste0(CC, "Other oligosaccharide degrading"), any_hit(paste0("Complex_carbon_degradation__", c("beta-xylosidase__K01198",
       "beta-mannosidase__K01192", "beta-galactosidase__K01190", "beta-galactosidase__K12111", "beta-galactosidase__K12308")))),
  # halogenated compounds, perchlorate, chlorite, arsenite
  rule(HALO[1], any_hit("Halogenated_compound_utilization__E3.8.1.2__K01560")),
  rule(HALO[2], any_hit("Halogenated_compound_utilization__pcpC__K15241")),
  rule(HALO[3], any_hit("Halogenated_compound_utilization__cprA__K21566")),
  rule(HALO[4], any_hit("Halogenated_compound_utilization__pceA__K21647")),
  rule(paste0(SUB, "Halogenated compounds degradation"), any_hit(HALO)),
  rule(paste0(SUB, "Perchlorate reduction"), any_hit(c("Perchlorate_reduction__pcrA__TIGR03479", "Perchlorate_reduction__pcrB__TIGR03478"))),
  rule(paste0(SUB, "Chlorite reduction"), any_hit("Chlorite_reduction__cld__K09162")),
  rule(paste0(SUB, "Arsenite reduction for detoxification"), any_hit(c("As_cycling__arsC_(grx)__arsC_glut", "As_cycling__arsC_(trx)__arsC_thio"))),
  # nitriles and ammonia scavenging
  rule(paste0(SUB, "Nitrile degradation to amides"), any_hit(c("Nitrile_hydration__nthA__K01721", "Nitrile_hydration__nthB__K20807"))),
  rule(paste0(SUB, "Ammonia scavenging from cyanate"), any_hit(paste0(AMS, "__cynS__K01725"))),
  rule(paste0(SUB, "Ammonia scavenging from nitriles"), any_hit(paste0(AMS, "__nit__K01501"))),
  rule(paste0(SUB, "Ammonia scavenging from urea"), any_hit(paste0(AMS, c("__ureA__K01430", "__ureB__K01429", "__ureC__K01428", "__ureAB__K14048")))),
  rule(paste0(SUB, "Ammonia scavenging from formamide"), any_hit(paste0(AMS, "_/_C1_Metabolism__amiF__K01455"))),
  rule(paste0(SUB, "Ammonia scavenging from methylamine"), any_hit(paste0(AMS, "_/_C1_Metabolism__", c("qhpA__K08685", "mauA__K15228", "mauB__K15229")))),
  # hydrogenases, CO, C1
  rule("Resource Use:Chemotrophy:chemolithoautotrophy:H2 oxidation and/or production",
       any_hit(paste0("Hydrogenases__", c("fefe-group-a13__fefe-group-a13", "fefe-group-a2__fefe-group-a2", "fefe-group-a4__fefe-group-a4",
       "fefe-group-b__fefe-group-b", "fefe-group-c1__fefe-group-c1", "fefe-group-c2__fefe-group-c2", "fefe-group-c3__fefe-group-c3",
       "fe__fe", "nife-group-1__nife-group-1", "nife-group-2ade__nife-group-2ade", "nife-group-2bc__nife-group-2bc",
       "nife-group-3abd__nife-group-3abd", "nife-group-3c__nife-group-3c", "nife-group-4a-g__nife-group-4a-g", "nife-group-4hi__nife-group-4hi")))),
  rule("Resource Use:aerobic CO oxidation", any_hit("C1_metabolism__coxL__K03520")),
  rule(paste0(C1, "formate oxidation"), any_hit(c("C1_Metabolism__fdh__K00122", "C1_metabolism__fdoG__K00123"))),
  rule(paste0(C1, "formaldehyde oxidation direct"), any_hit("C1_metabolism__fdhA__K00148")),
  rule(paste0(C1, "formaldehyde oxidation glutathione pathway"), any_hit(c("C1_Metabolism__gfa__K03396", "C1_metabolism__frmA__K00121", "C1_Metabolism__frmB__K01070"))),
  rule(paste0(C1, "formaldehyde oxidation THMPT pathway"), any_hit(c("C1_metabolism__fae__K10713", "C1_Metabolism__fae-hps__K13812"))),
  rule(paste0(C1, "formaldehyde oxidation mycothiol pathway"), any_hit("C1_Metabolism__mscR__K00153")),
  rule(paste0(C1, "formaldehyde oxidation"), any_hit(paste0(C1, "formaldehyde oxidation ", c("direct", "glutathione pathway", "THMPT pathway", "mycothiol pathway")))),
  # iron oxidation and reduction
  rule(paste0(FE, "oxidation:foxABC"), any_hit(c("Iron_cycling__FoxA__FoxA", "Iron_cycling__FoxB__FoxB", "Iron_cycling__FoxC__FoxC"))),
  rule(paste0(FE, "oxidation:foxEYZ"), any_hit(c("Iron_cycling__FoxE__FoxE", "Iron_cycling__FoxY__FoxY", "Iron_cycling__FoxZ__FoxZ"))),
  rule(paste0(FE, "oxidation:Cyc2_repCluster1"), any_hit("Iron_cycling__Cyc2_repCluster1__Cyc2_repCluster1")),
  rule(paste0(FE, "oxidation:sulfocyanin"), any_hit("Iron_cycling__sulfocyanin__sulfocyanin")),
  rule(paste0(FE, "reduction:mtrCAB"), all_hit(c("Iron_cycling__MtrA__MtrA", "Iron_cycling__MtrB_TIGR03509__MtrB_TIGR03509", "Iron_cycling__MtrC_TIGR03507__MtrC_TIGR03507"))),
  rule(paste0(FE, "reduction:omcF"), any_hit("Iron_cycling__OmcF__OmcF")),
  rule(paste0(FE, "reduction:omcS"), any_hit("Iron_cycling__OmcS__OmcS")),
  rule(paste0(FE, "reduction:omcZ"), any_hit("Iron_cycling__OmcZ__OmcZ")),
  rule(paste0(FE, "reduction:FmnA"), any_hit("Iron_cycling__FmnA__FmnA")),
  rule(paste0(FE, "reduction:DFE_operons"), any_hit(paste0("Iron_cycling__DFE_", c("0448", "0449", "0450", "0451", "0461", "0462", "0463", "0464", "0465"),
                                                           "__DFE_", c("0448", "0449", "0450", "0451", "0461", "0462", "0463", "0464", "0465"))))
)

# ======================================================================================================================
# 2. Redefined and added traits on the combined matrix (step 4): microtrait traits + additional traits + microtrait
#    HMM hits + microtrait rules. replace = TRUE: the microtrait trait of that name is replaced.
# ======================================================================================================================
CO2 = "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:"
NA_ = "Resource Acquisition:Substrate assimilation:N compounds:"
ARO = "Resource Use:Chemotrophy:chemoorganoheterotrophy:aerobic respiration:"
ETC = paste0(ARO, "electron transport chain: ETC complex ")
DEN = "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):denitrification "
ANR = "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:"
STE = paste0(ANR, "S as terminal electron acceptor:")
LITHO = "Resource Use:Chemotrophy:chemolithoautotrophy:"
MG = paste0(ANR, "methanogenesis")
MMG = paste0(ANR, "methylotrophic methanogenesis:from ")
HBL = c("4hbl1", "4hbl2", "4hbl3")

matrix_trait_rules = list(
  # CO2 fixation
  rule(paste0(CO2, "Calvin Cycle"), any_hit(c("prk", "rbcS", "rbcL", "Carbon_fixation__Form_I__rubisco_form_I", "Carbon_fixation__Form_II__rubisco_form_II")), replace = TRUE),
  rule(paste0(CO2, "3-hydroxypropionate pathway"), any_hit(c("mcr", "asd1", "acr")), replace = TRUE),
  rule(paste0(CO2, "3-hydroxypropionate/4-hydroxybutyrate pathway"),
       any_hit(c(HBL, "Carbon_fixation__4hbl_arch__K18593", paste0("pcc", 1:6), "abfD")), replace = TRUE),
  rule(paste0(CO2, "dicarboxylate-hydroxybutyrate pathway"), any_hit(HBL), replace = TRUE),
  rule(paste0(CO2, "reductive acetyl-CoA pathway"), any_hit(c("cooS", "acsB", "cdhA", "cdhB", "cdhC", "acsC", "acsD")), replace = TRUE),
  rule(paste0(CO2, "reductive citric acid pathway"),
       any_hit(c("aclA", "aclB")) | all_hit(c("oforA", "oforB", "oforC", "oforD")) | any_hit(c("porA", "porB", "porD", "porG")), replace = TRUE),
  rule(paste0(CO2, "carboxysome"), any_hit(c("ccmK", "ccmL", "ccmM", "ccmN", "ccmO")), replace = TRUE),
  # methane, methanol, C1 assimilation (the pMMO column is renamed to "aerobic methane oxidation pathway" in step 4)
  # sMMO (mmoXYZCD) is aerobic; this column was formerly named "anaerobic methane oxidation pathway" (renamed 2026-11-15).
  # mmoX-like hits also come from related soluble di-iron monooxygenases, so it alone does not indicate methanotrophy.
  rule(paste0(C1, "soluble methane monooxygenase (sMMO)"), any_hit(c("mmoX", "mmoY", "mmoZ", "mmoC", "mmoD"))),
  rule(paste0(C1, "methanol oxidation pathway calcium"), any_hit(c("C1_metabolism__mxaF__mxaF_v2", "mxaJ", "mxaG", "mxaI", "mxaA", "mxaC", "mxaD", "mxaK", "mxaL"))),
  rule(paste0(C1, "methanol oxidation pathway lanthanide"), any_hit("C1_metabolism__xoxF_v2")),
  rule(paste0(C1, "H4F pathway"), any_hit("fchA"), replace = TRUE),
  rule(paste0(C1, "PHB cycle"), any_hit(c("phbC", "phaZ", "phaZ2")), replace = TRUE),
  rule(paste0(C1, "formaldehyde assimilation with serine pathway"), any_hit(c("glyA", "agxt", "hprA", "mtkB")), replace = TRUE),
  rule(paste0(C1, "formaldehyde assimilation with RuMP pathway"), any_hit(c("hxlA", "hps-phi")), replace = TRUE),
  # N assimilation
  rule(paste0(NA_, "assimilatory nitrate reduction"), any_hit(c("nasA", "nasB", "narB")), replace = TRUE),
  rule(paste0(NA_, "nitrogen fixation"), any_hit(c("nifD", "nifK", "nifH", "anfG", "vnfD", "vnfG", "vnfK", "vnfH")), replace = TRUE),
  rule(paste0(NA_, "ammonia assimilation to aspartate"), any_hit(c("aspB", "aspC", "yhdR")), replace = TRUE),
  rule(paste0(NA_, "ammonia assimilation to glutamate"), any_hit(c("gudB", "gdh2", "gdhA_1", "gdhA_2")), replace = TRUE),
  rule(paste0(NA_, "ammonia assimilation to glutamine"), any_hit("glnA"), replace = TRUE),
  rule("Resource Acquisition:Substrate assimilation:S compounds:assimilatory sulfate reduction", any_hit(c("cysI", "cysJ", "sir")), replace = TRUE),
  # aerobic respiration
  rule(paste0(ARO, "glyoxylate cycle"), any_hit("aceA"), replace = TRUE),
  rule(paste0(ARO, "TCA cycle"), any_hit(c("pdhD", "ogdh", "dlst")), replace = TRUE),
  rule(paste0(ETC, "I"), any_hit(paste0("nuo", LETTERS[1:14])), replace = TRUE),
  rule(paste0(ETC, "II"), any_hit(c("sdhA", "sdhB", "sdhC", "frdA", "frdB", "frdC")), replace = TRUE),
  rule(paste0(ETC, "III"), any_hit(c("qcrA", "fbcH", "petB_2", "petB_1", "qcrB")), replace = TRUE),
  rule(paste0(ETC, "IV"), any_hit(c("cyoA", "cyoB", "cyoC", "coxA", "coxB", "coxC", "qoxA", "qoxB", "qoxC", "ccoN", "ccoO", "ccoP")), replace = TRUE),
  # DNRA, denitrification steps
  rule("Resource Use:Chemotrophy:chemoorganoheterotrophy:anaerobic respiration:DNRA", any_hit(c("Nitrogen_cycling__nrfA__K03385", "Nitrogen_cycling__nrfH__K15876"))),
  rule(paste0(DEN, "nitrate to nitrite"), any_hit(c("narG", "narH", "narI_dsrM", "napA", "napB"))),
  rule(paste0(DEN, "nitrite to nitric oxide"), any_hit(c("nirS", "nirK"))),
  rule(paste0(DEN, "nitric oxide to nitrous oxide"), any_hit(c("norB", "norC"))),
  rule(paste0(DEN, "nitrous oxide to nitrogen"), any_hit("nosZ")),
  # sulfur compounds as electron acceptors
  rule(paste0(STE, "sulfur"), any_hit(c("sreA", "sreB", "sreC", "hydG", "hydB_4")), replace = TRUE),
  rule(paste0(STE, "sulfate"), any_hit(c("aprA", "aprB", "sat")), replace = TRUE),
  rule(paste0(STE, "sulfite"), any_hit(c("dsrA", "dsrB", "asrA", "asrB", "asrC", "mccA")), replace = TRUE),
  rule(paste0(STE, "DMSO"), any_hit(c("dmsA", "dmsB", "dmsC")), replace = TRUE),
  rule(paste0(STE, "DMSP"), any_hit("dddL"), replace = TRUE),
  rule(paste0(STE, "thiosulfate"), any_hit(c("phsA", "phsB", "phsC")), replace = TRUE),
  rule(paste0(STE, "tetrathionate"), any_hit(c("ttrA", "ttrB_dsrO", "ttrC")), replace = TRUE),
  # iron, arsenate, selenate as electron acceptors (iron reduction traits come from step 3)
  rule(paste0(ANR, "Fe as terminal electron acceptor:ferric ion"),
       any_hit(paste0(FE, "reduction:", c("mtrCAB", "omcF", "omcS", "omcZ", "DFE_operons", "FmnA"))), replace = TRUE),
  rule(paste0(ANR, "As as terminal electron acceptor:arsenate"), any_hit("As_cycling__arrA__arrA"), replace = TRUE),
  rule(paste0(ANR, "Se as terminal electron acceptor:selenate"),
       any_hit(c("Selenate_reduction__YgfK__K12527", "Selenate_reduction__xdhD__K12528", "Selenate_reduction__ygfM__K12529", "serA", "serB", "serC")), replace = TRUE),
  # methanogenesis
  rule(MG, any_hit(c("mcrA", "mcrB", "mcrC", "mcr2", "mcrG", "mcrD"))),
  rule(paste0(ANR, "hydrogenotrophic methanogenesis"),
       any_hit(c(paste0("fwd", c("A", "B", "C", "D", "F", "H", "G", "E")), "ftr", "mtdch", "hmd")) & has(MG), replace = TRUE),
  rule(paste0(ANR, "acetoclastic methanogenesis"), any_hit(c("cdhC", "acsC", "acsD")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "methanethiol"), any_hit("mmtsA") & has(MG), replace = TRUE),
  rule(paste0(MMG, "methanol"), any_hit(c("mtaB", "mtaC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "TMAO"), any_hit(c("torA", "torZ", "torC", "torY")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "monomethylamine"), any_hit(c("mtbA", "mtmB", "mtmC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "dimethylamine"), any_hit(c("mtbA", "mtbB", "mtbC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "trimethylamine"), any_hit(c("mtbA", "mttB", "mttC")) & has(MG), replace = TRUE),
  # chemolithoautotrophy
  rule(paste0(LITHO, "anaerobic ammonia oxidation"), any_hit(c("hzsA", "hzsB", "hzsC", "hdh")), replace = TRUE),
  rule(paste0(LITHO, "nitrite oxidation"), any_hit(c("Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA", "Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB")), replace = TRUE),
  rule(paste0(LITHO, "sulfide oxidation"), any_hit(c("fccA", "fccB", "sqr")), replace = TRUE),
  rule(paste0(LITHO, "sulfur oxidation"), any_hit(c("dsrA", "dsrB", "dsrE", "dsrF", "dsrH")), replace = TRUE),
  rule(paste0(LITHO, "sulfite oxidation"), any_hit(c("aprA", "aprB", "sat", "sorA", "sorB", "soeA", "soeB", "soeC")), replace = TRUE),
  rule(paste0(LITHO, "thiosulfate oxidation"), any_hit(c("Sulfur_cycling_enzymes_(detailed)__soxA__soxA", "soxB", "Sulfur_cycling_enzymes_(detailed)__soxX__soxX",
       "Sulfur_cycling_enzymes_(detailed)__soxYZ__soxYZ_like_carrier", "doxA", "doxD", "tsdA")), replace = TRUE),
  rule(paste0(LITHO, "iron oxidation"), any_hit(c(paste0(FE, "oxidation:", c("foxABC", "foxEYZ")), "pioA",
       paste0(FE, "oxidation:", c("Cyc2_repCluster1", "sulfocyanin")))), replace = TRUE),
  rule(paste0(LITHO, "arsenite oxidation"), any_hit("As_cycling__arxA__arxA")),
  rule(paste0(LITHO, "Mn compounds as electron donor"), any_hit(paste0("Manganese_cycling__Manganese_oxidase_", c("K06324", "K22348", "K22349", "K22350"),
       "__", c("K06324", "K22348", "K22349", "K22350"))))
)
