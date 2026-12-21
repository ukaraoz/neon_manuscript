### Trait definitions (rules) used by 03_hmmhits2traits.R and 04_build_trait_matrix.R.
### Transcribed from scripts/hmmhits2traits.R and scripts/prepare_analysis_inputs_traits.R (all-binning run); same
### trait names (including existing typos, e.g. "Hemicullulose", the doubled "Resource Use:Amino acid utilization:"),
### same genes, same order (NEON changes since are dated in the comments). See lib.R for rule(), any_hit(), all_hit(), has().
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
  # name fixed 2026-12-03 (was paste0(AA, AA, ...): the prefix appeared twice)
  rule(paste0(AA, "Ornithine/acetylornithine aminotransferase"),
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
  rule(paste0(SUB, "Ammonia scavenging from formamide"), any_hit(paste0(AMS, "_/_C1_Metabolism__amiF__K01455"))),
  rule(paste0(SUB, "Ammonia scavenging from methylamine"), any_hit(paste0(AMS, "_/_C1_Metabolism__", c("qhpA__K08685", "mauA__K15228", "mauB__K15229")))),
  # hydrogenases, CO, C1
  rule("Resource Use:Chemotrophy:chemolithoautotrophy:H2 oxidation and/or production",
       any_hit(paste0("Hydrogenases__", c("fefe-group-a13__fefe-group-a13", "fefe-group-a2__fefe-group-a2", "fefe-group-a4__fefe-group-a4",
       "fefe-group-b__fefe-group-b", "fefe-group-c1__fefe-group-c1", "fefe-group-c2__fefe-group-c2", "fefe-group-c3__fefe-group-c3",
       "fe__fe", "nife-group-1__nife-group-1", "nife-group-2ade__nife-group-2ade", "nife-group-2bc__nife-group-2bc",
       "nife-group-3abd__nife-group-3abd", "nife-group-3c__nife-group-3c", "nife-group-4a-g__nife-group-4a-g", "nife-group-4hi__nife-group-4hi")))),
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

# trace-gas traits (2026-12-18): new top-level branch, and the curated PMO column as it is named during the rules
TG = "Trace gas cycling:"
PMO_RAW = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway"
# inputs of the derived chemolithotrophy traits at the end of matrix_trait_rules (2026-12-18)
LITHO_GROWTH_DONORS = paste0(LITHO, c("aerobic ammonia oxidation", "nitrite oxidation", "sulfide oxidation", "sulfur oxidation",
  "sulfite oxidation", "thiosulfate oxidation", "iron oxidation", "arsenite oxidation", "H2 oxidation:aerobic, low affinity",
  "H2 oxidation:anaerobic respiratory", "CO oxidation:anaerobic (Ni-CODH)"))
CO2_FIX_PATHWAYS = paste0(CO2, c("Calvin Cycle", "3-hydroxypropionate/4-hydroxybutyrate pathway", "reductive acetyl-CoA pathway",
  "reductive citric acid pathway"))
PCOMP = "Resource Acquisition:Substrate assimilation:P compounds:"
CP_LYASE = setNames(paste0("Phosphonate_degradation:C-P_lyase__phn", c("G", "H", "I", "J", "K", "L", "M"), "__",
                           c("K06166", "K06165", "K06164", "K06163", "K05781", "K05780", "K06162")), c("G", "H", "I", "J", "K", "L", "M"))
matrix_trait_rules = list(
  # urea hydrolysis (changed 2026-12-18; was "Ammonia scavenging from urea" = any urease subunit from the additional
  # HMMs, which duplicated microtrait's Stress pH "urease system" (any subunit, microtrait HMMs; 1,735 vs 1,828 MAGs,
  # r = 0.96) and let in single small-subunit hits). Now: the catalytic alpha subunit ureC plus at least one structural
  # partner (ureA, ureB, or the fused ureAB), each from either HMM source; it is in this step 4 list because step 3
  # sees only the additional HMMs. Urease's main role in soil is N acquisition from urea; its acid-tolerance role
  # stays as microtrait's "urease system" under Stress Tolerance (kept on request).
  # The K01427 whole-urease model (eukaryotic type) hits 1 MAG and is not used.
  rule(paste0("Resource Acquisition:Substrate degradation:", "urea hydrolysis (urease)"),
       any_hit(c("ureC", paste0(AMS, "__ureC__K01428"))) &
       any_hit(c("ureA", "ureB", "ureAB", paste0(AMS, c("__ureA__K01430", "__ureB__K01429", "__ureAB__K14048"))))),
  # CO2 fixation
  # Calvin cycle (changed 2026-12-18; was any one of prk, rbcS, rbcL, form I or form II RuBisCO: 836 MAGs). Now needs
  # both enzymes unique to the cycle: phosphoribulokinase (prk) AND a RuBisCO large subunit (rbcL, form I or form II
  # model): 449 MAGs. RuBisCO without prk (177 MAGs) includes archaeal form III (nucleotide salvage, not Calvin) and
  # rbcS-only hits (27, no catalytic subunit); prk alone (186) is a weak call (large kinase family). Some one-gene
  # MAGs are likely true Calvin organisms missing a gene (median completeness 67-71% vs 73% for prk + RuBisCO).
  rule(paste0(CO2, "Calvin Cycle"),
       has("prk") & any_hit(c("rbcL", "Carbon_fixation__Form_I__rubisco_form_I", "Carbon_fixation__Form_II__rubisco_form_II")), replace = TRUE),
  rule(paste0(CO2, "3-hydroxypropionate pathway"), any_hit(c("mcr", "asd1", "acr")), replace = TRUE),
  rule(paste0(CO2, "3-hydroxypropionate/4-hydroxybutyrate pathway"),
       any_hit(c(HBL, "Carbon_fixation__4hbl_arch__K18593", paste0("pcc", 1:6), "abfD")), replace = TRUE),
  rule(paste0(CO2, "dicarboxylate-hydroxybutyrate pathway"), any_hit(HBL), replace = TRUE),
  # reductive acetyl-CoA pathway (Wood-Ljungdahl) (changed 2026-12-17): requires the CODH/ACS complex: acetyl-CoA
  # synthase (acsB or archaeal cdhC) AND CO dehydrogenase (acsA/cooS or archaeal cdhA) AND >= 1 corrinoid iron-sulfur
  # protein subunit (acsC/acsD or archaeal cdhE/cdhD). A lone CODH (cooS, cdhA) is not used: monofunctional Ni-CODH
  # also serves CO oxidation (26 of the former 74 NEON calls had no ACS). The complex also runs oxidatively (acetate
  # oxidation in sulfate reducers, syntrophs), so the trait marks the complex, not CO2 fixation per se.
  rule(paste0(CO2, "reductive acetyl-CoA pathway"),
       any_hit(c("acsB", "cdhC")) &
       any_hit(c("cooS", "Carbon_fixation__cooS__K00198", "cdhA")) &
       any_hit(c("acsC", "acsD", "Carbon_fixation__cdhD__K00194", "Carbon_fixation__cdhE__K00197")), replace = TRUE),
  # rTCA (changed 2026-12-17): requires ATP-citrate lyase (both subunits, from microtrait or the additional HMMs) AND a
  # 2-oxoacid:ferredoxin oxidoreductase (OFOR or POR) for the reductive carboxylations. POR/OFOR alone are no longer
  # used: they also serve pyruvate and 2-oxoglutarate oxidation in heterotrophs (656 of the former 773 NEON calls were
  # POR-only). Lone ACL subunits are not used (in NEON they come mostly from Udaeobacter, Patescibacteria). The
  # citryl-CoA synthetase/lyase variant (ccsAB/ccl, Aquificota) has no HMM here.
  rule(paste0(CO2, "reductive citric acid pathway"),
       any_hit(c("aclA", "Carbon_fixation__aclA__acetate_citrate_lyase_aclA")) &
       any_hit(c("aclB", "Carbon_fixation__aclB__acetate_citrate_lyase_aclB")) &
       (all_hit(c("oforA", "oforB")) | any_hit(c("porA", "porB", "porD", "porG", "por"))), replace = TRUE),
  rule(paste0(CO2, "carboxysome"), any_hit(c("ccmK", "ccmL", "ccmM", "ccmN", "ccmO")), replace = TRUE),
  # methane, methanol, C1 assimilation (the pMMO column is renamed to "aerobic methane oxidation pathway" in step 4)
  # sMMO (mmoXYZCD) is aerobic; this column was formerly named "anaerobic methane oxidation pathway" (renamed 2026-11-15).
  # Requires the hydroxylase: mmoX and (mmoY or mmoZ), from microtrait or the v5 KOfam models (K16157-9) (changed
  # 2026-12-03). A lone mmoX is not used: mmoX-like hits also come from the related soluble di-iron monooxygenases
  # (in NEON, all 8 lone-mmoX genomes score best as alkene or butane monooxygenase; step 5 SDIMO_alpha_call).
  rule(paste0(C1, "soluble methane monooxygenase (sMMO)"),
       any_hit(c("mmoX", "Methane_metabolism__mmoX__K16157")) &
       any_hit(c("mmoY", "mmoZ", "Methane_metabolism__mmoY__K16158", "Methane_metabolism__mmoZ__K16159")), replace = TRUE),
  # ---- hydrogen metabolism by physiological role (2026-12-03; HydDB / Greening et al. 2016 classification) ----
  # Replaces the pooled "H2 oxidation and/or production" (all 15 hydrogenase models; still computed in step 3 but not
  # in the final columns). [NiFe] group 1 subgroups come from the step 9 tree (hyd_* columns, see step 4); the other
  # groups from the additional-HMM hydrogenase models. Methanogens = genomes with mcr (methyl-coenzyme M reductase).
  # [NiFe] group 1h: high-affinity, O2-tolerant uptake of atmospheric H2 (persistence; soil H2 sink)
  rule(paste0(LITHO, "H2 oxidation:atmospheric, high affinity"), has("hyd_1h")),
  # [NiFe] groups 1d, 1f, 2a: aerobic respiratory H2 uptake at elevated H2 (hydrogenotrophic/knallgas growth, H2 recycling
  # in N2 fixers); 2a from the tree (the HMM set has one model for 2a/2d/2e)
  rule(paste0(LITHO, "H2 oxidation:aerobic, low affinity"), has("hyd_aerobic_low")),
  # [NiFe] groups 1a, 1b, 1e, 1i, 1j: H2 as electron donor for anaerobic respiration (sulfate, sulfur, fumarate,
  # metals); 1c left out (2026-12-03: in NEON mostly aerobic Acidobacteriota, e.g. Terriglobales, where its role is not
  # established), 1g left out (doubtful calls), 1k counted in hydrogenotrophic methanogenesis
  rule(paste0(LITHO, "H2 oxidation:anaerobic respiratory"), has("hyd_anaerobic")),
  # CO oxidation (added 2026-12-18). Aerobic: >= 1 form I CoxL (AYxCSFR motif, step 3b); the coxL models alone also
  # hit form II CoxL-like proteins (not CO dehydrogenases) and other molybdopterin enzymes (K03520 hit 2,886 MAGs;
  # 1,416 have form I). coxS/coxM are not required (not form-specific; 95% of form I MAGs have them). Replaces the
  # step 3 draft "Resource Use:aerobic CO oxidation" (any K03520 hit), which was not in the final matrix.
  # Anaerobic: Ni-CODH (cooS/acsA or archaeal cdhA) without acetyl-CoA synthase (acsB, cdhC), i.e. not part of a
  # CODH/ACS complex (26 MAGs; 8 with cooF). Weak call: a lone Ni-CODH may also serve CO detoxification, or be a
  # reductive acetyl-CoA pathway whose ACS genes are missing from an incomplete MAG.
  rule(paste0(LITHO, "CO oxidation:aerobic (form I CoxL)"), has("coxl_form1")),
  rule(paste0(LITHO, "CO oxidation:anaerobic (Ni-CODH)"),
       any_hit(c("cooS", "Carbon_fixation__cooS__K00198", "cdhA")) & !any_hit(c("acsB", "cdhC"))),
  # [NiFe] groups 3b/3d (model 3a/3b/3d) and 3c, outside methanogens: cytoplasmic bidirectional, NAD(P)- or
  # bifurcation-coupled hydrogenases that oxidize or produce H2 to balance reductant (3a and methanogen 3c/Mvh go to
  # hydrogenotrophic methanogenesis)
  rule("Resource Use:Chemotrophy:chemoorganoheterotrophy:redox balancing:bidirectional H2 cycling",
       any_hit(c("Hydrogenases__nife-group-3abd__nife-group-3abd", "Hydrogenases__nife-group-3c__nife-group-3c")) & !any_hit(c("mcrA", "mcrB", "mcrC", "mcr2", "mcrG", "mcrD"))),
  # [FeFe] groups A1/A3: fermentative H2 production (disposal of reduced ferredoxin/NADH, incl. electron bifurcation)
  rule("Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation:H2 production", any_hit("Hydrogenases__fefe-group-a13__fefe-group-a13")),

  # not used: [NiFe] 2b/2c and [FeFe] group C (H2 sensing, regulatory); [FeFe] A2/A4/B and [Fe] have no NEON hits
  # other soluble di-iron monooxygenases (v5 KOfam, added 2026-12-03): the two hydroxylase subunits, not a single subunit,
  # since the large subunits of this family cross-hit; butane has a model for its large subunit (bmoX) only
  rule(paste0(SUB, "hydrocarbon oxidation:propane monooxygenase"),
       all_hit(c("Hydrocarbon_oxidation:Propane_monooxygenase__prmA__K18223", "Hydrocarbon_oxidation:Propane_monooxygenase__prmC__K18224"))),
  rule(paste0(SUB, "hydrocarbon oxidation:toluene monooxygenase"),
       all_hit(c("Hydrocarbon_oxidation:Toluene_monooxygenase__tmoA__K15760", "Hydrocarbon_oxidation:Toluene_monooxygenase__tmoE__K15764"))),
  rule(paste0(SUB, "hydrocarbon oxidation:phenol/toluene 2-monooxygenase"),
       all_hit(c("Hydrocarbon_oxidation:Phenol_monooxygenase__dmpN__K16242", "Hydrocarbon_oxidation:Phenol_monooxygenase__dmpL__K16243"))),
  rule(paste0(SUB, "hydrocarbon oxidation:alkene monooxygenase"),
       all_hit(c("Hydrocarbon_oxidation:Alkene_monooxygenase__etnC__K22353", "Hydrocarbon_oxidation:Alkene_monooxygenase__etnA__K22354"))),
  rule(paste0(SUB, "hydrocarbon oxidation:butane monooxygenase (soluble)"),
       any_hit("Hydrocarbon_oxidation:Butane_monooxygenase__bmoX__K21317")),
  # calcium-dependent methanol oxidation (changed 2026-12-18; was any one of mxaF or 8 accessory mxa genes: 792 MAGs,
  # 789 of them without MxaF, mostly mxaD or mxaJ alone). Now needs the catalytic subunit MxaF (any of the three MxaF
  # models): 3 MAGs. In soil methanol oxidation runs mostly through lanthanide-dependent XoxF (679 MAGs).
  rule(paste0(C1, "methanol oxidation pathway calcium"),
       any_hit(c("C1_metabolism__mxaF__mxaF_v2", "C1_metabolism__mxaF__K14028", "mxaF")), replace = TRUE),
  rule(paste0(C1, "methanol oxidation pathway lanthanide"), any_hit("C1_metabolism__xoxF_v2")),
  rule(paste0(C1, "H4F pathway"), any_hit("fchA"), replace = TRUE),
  rule(paste0(C1, "PHB cycle"), any_hit(c("phbC", "phaZ", "phaZ2")), replace = TRUE),
  # serine pathway (changed 2026-12-18): requires the malyl-CoA branch that defines the serine cycle: malate-CoA ligase
  # (mtkB) AND malyl-CoA lyase (mcl). glyA, agxt (sgaA) and hprA are no longer sufficient: SHMT and serine-glyoxylate
  # aminotransferase are near-universal (glyA alone gave 3,050 of the former 5,386 NEON calls), and mcl alone is also
  # part of the ethylmalonyl-CoA pathway. microtrait has no mtkA model.
  rule(paste0(C1, "formaldehyde assimilation with serine pathway"), all_hit(c("mtkB", "mcl")), replace = TRUE),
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
  # sulfate as electron acceptor (changed 2026-12-18): reductive-type DsrAB on the step 11 tree (aLWR >= 0.7;
  # dsr_reductive, joined in step 4) AND APS reductase (aprA/aprB, microtrait or additional HMMs). sat alone is sulfate
  # assimilation (1,189 of the former 1,383 NEON calls); aprAB without reductive DsrAB is mostly reverse APS reductase
  # in sulfur oxidizers.
  rule(paste0(STE, "sulfate"), has("dsr_reductive") &
       any_hit(c("aprA", "aprB", "Sulfur_cycling__aprA__aprA", "Sulfur_cycling_enzymes_(detailed)__aprB__aprB")), replace = TRUE),
  # sulfite as electron acceptor (changed 2026-12-18): reductive-type DsrAB (dsr_reductive), or the complete anaerobic
  # sulfite reductase AsrABC, or MccA. Oxidative-type (reverse) DsrAB no longer counts (12 NEON genomes).
  rule(paste0(STE, "sulfite"), has("dsr_reductive") | all_hit(c("asrA", "asrB", "asrC")) | any_hit("mccA"), replace = TRUE),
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
  # methanogenesis. ANME (column anme, set in step 4 from trait_matrix.anme_taxa, GTDB lineages; 2026-12-18, signed off)
  # carry the same genes but run them in reverse (anaerobic CH4 oxidation): no methanogenesis (all subtraits below need
  # MG), anaerobic methane oxidation instead.
  rule(MG, any_hit(c("mcrA", "mcrB", "mcrC", "mcr2", "mcrG", "mcrD")) & !has("anme")),
  rule(paste0(C1, "anaerobic methane oxidation (reverse methanogenesis)"), any_hit(c("mcrA", "mcrB", "mcrC", "mcr2", "mcrG", "mcrD")) & has("anme")),
  # CO2 reduction genes or a methanogen hydrogenase ([NiFe] 1k Vho from the step 9 tree, 3a/3b/3d model (3a Frh), 3c Mvh,
  # 4h/4i Eha/Ehb, [Fe] Hmd), in a genome with mcr (hydrogenases added 2026-12-03)
  rule(paste0(ANR, "hydrogenotrophic methanogenesis"),
       (any_hit(c(paste0("fwd", c("A", "B", "C", "D", "F", "H", "G", "E")), "ftr", "mtdch", "hmd")) | has("hyd_1k") |
        any_hit(c("Hydrogenases__nife-group-3abd__nife-group-3abd", "Hydrogenases__nife-group-3c__nife-group-3c", "Hydrogenases__nife-group-4hi__nife-group-4hi", "Hydrogenases__fe__fe"))) & has(MG), replace = TRUE),
  rule(paste0(ANR, "acetoclastic methanogenesis"), any_hit(c("cdhC", "acsC", "acsD")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "methanethiol"), any_hit("mmtsA") & has(MG), replace = TRUE),
  rule(paste0(MMG, "methanol"), any_hit(c("mtaB", "mtaC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "TMAO"), any_hit(c("torA", "torZ", "torC", "torY")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "monomethylamine"), any_hit(c("mtbA", "mtmB", "mtmC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "dimethylamine"), any_hit(c("mtbA", "mtbB", "mtbC")) & has(MG), replace = TRUE),
  rule(paste0(MMG, "trimethylamine"), any_hit(c("mtbA", "mttB", "mttC")) & has(MG), replace = TRUE),
  # chemolithoautotrophy
  rule(paste0(LITHO, "anaerobic ammonia oxidation"), any_hit(c("hzsA", "hzsB", "hzsC", "hdh")), replace = TRUE),
  # nitrite oxidation (changed 2026-12-18): a protein placed in a nitrite oxidoreductase group on the NxrA reference
  # tree (steps 14-15; Nitrospira/Nitrospina, Nitrotoga, Nitrobacter/Nitrococcus/Nitrolancea NXR; aLWR >= 0.7, 0.5 for
  # Nitrospira-type). Was nxrA or nxrB (26 MAGs), then nxrA and nxrB (14, interim): one HMM does not separate NXR from
  # NarG and other DMSO reductase family members.
  rule(paste0(LITHO, "nitrite oxidation"), has("nxr_tree"), replace = TRUE),
  # [NiFe] group 4: membrane-bound, energy-converting H2 evolution coupled to ion translocation (formate hydrogenlyase,
  # Ech, Mbh; e.g. formate or CO oxidation). Was: any nife-group-4a-g HMM hit (116 MAGs; the HMM also catches 4f, which
  # lacks the C-terminal [NiFe] motif, and lineages without HypA-F). Now (2026-12-18, signed off): hyd4_h2 from step 4
  # section 1g = large subunit placed in 4a-4e on the group 4 reference tree + HypA-F maturation genes (>= 4 of 6, or
  # fewer in a < 70% complete MAG whose GTDB family has the set with the same subgroup).
  rule("Resource Use:Chemotrophy:chemoorganoheterotrophy:energy-converting H2 evolution", has("hyd4_h2")),
  # sulfide oxidation: the complete flavocytochrome c sulfide dehydrogenase (FccA and FccB), or sulfide:quinone
  # oxidoreductase together with the Sox pathway (soxB) (changed 2026-12-03; sqr alone is mostly sulfide detoxification
  # in heterotrophs, and a single fcc subunit can be a related cytochrome or flavoprotein)
  rule(paste0(LITHO, "sulfide oxidation"), all_hit(c("fccA", "fccB")) | (has("sqr") & has("soxB")), replace = TRUE),
  # sulfur oxidation via reverse dissimilatory sulfite reductase (rDsr): genomes whose DsrA/DsrB place in the oxidative
  # DsrAB type on the step 11 reference tree (Mueller et al. 2015; Diao et al. 2023), aLWR >= 0.7 (dsr_oxidative, joined in
  # step 4). Changed 2026-12-03 from a gene-content rule (dsrAB with dsrEFH and without dsrD), which the tree showed
  # included 5 reductive-type genomes (Nitrospirota UBA9217/UBA6898/UBA6902, Acidobacteriota) and missed 2 oxidative ones
  # without dsrEFH in the MAG (Thiobacillaceae, Myxococcaceae).
  rule(paste0(LITHO, "sulfur oxidation"), has("dsr_oxidative"), replace = TRUE),
  # sulfite oxidation: the dedicated sulfite dehydrogenases, periplasmic SorAB or the complete cytoplasmic SoeABC
  # (changed 2026-12-03; aprAB and sat were dropped: sat is mostly sulfate assimilation and aprAB runs in both
  # directions, so they also mark sulfate reducers and assimilators; soeA alone can be another DMSO-reductase-family enzyme)
  # (changed again 2026-12-18; was sorA OR sorB OR SoeABC: 513 MAGs, 366 of them sorB alone). SorB is only the small
  # cytochrome c subunit, so SorAB now needs both subunits; SoeABC stays complete-only. 147 MAGs (all SoeABC; Alpha- and
  # Gammaproteobacteria). The microtrait sorA model (K05301) hits no NEON MAG, probably because SorA proteins score
  # best with the related soxC model and microtrait assigns each protein to its best model; telling them apart would
  # need a tree.
  rule(paste0(LITHO, "sulfite oxidation"), all_hit(c("sorA", "sorB")) | all_hit(c("soeA", "soeB", "soeC")), replace = TRUE),
  # thiosulfate oxidation (changed 2026-12-18; was any one of soxA, soxB, soxX, soxYZ, doxA, doxD, tsdA: 1,713 MAGs).
  # Now the Sox core: SoxB AND SoxY AND SoxZ (SoxYZ from the separate or the fused model): 265 MAGs (Alpha- and
  # Gammaproteobacteria, Methylomirabilota). SoxAX not required (models weak: soxX hits 7 MAGs; requiring it gives 92);
  # SoxCD not required (without it Sox still oxidizes thiosulfate, storing sulfur). doxD dropped: doxA has no hits, and
  # a lone doxD (908 MAGs, mostly Acidobacteriota, Actinomycetota) is likely the unrelated DoxD-like membrane protein
  # family. tsdA moved to its own trait (below).
  rule(paste0(LITHO, "thiosulfate oxidation"),
       any_hit(c("soxB", "Sulfur_cycling_enzymes_(detailed)__soxB__soxB")) &
       any_hit(c("Sulfur_cycling_enzymes_(detailed)__soxY__soxY", "Sulfur_cycling_enzymes_(detailed)__soxYZ__soxYZ_like_carrier")) &
       any_hit(c("Sulfur_cycling_enzymes_(detailed)__soxZ__soxZ", "Sulfur_cycling_enzymes_(detailed)__soxYZ__soxYZ_like_carrier")), replace = TRUE),
  # thiosulfate oxidation to tetrathionate (added 2026-12-18): thiosulfate dehydrogenase TsdA, a 2-electron step used
  # by many heterotrophs as supplementary energy or a redox sink; source of tetrathionate for tetrathionate reducers.
  # Kept apart from "thiosulfate oxidation" (Sox) so it can be left out of chemolithotrophy counts.
  rule(paste0(LITHO, "thiosulfate oxidation to tetrathionate (TsdA)"), has("tsdA")),
  # iron oxidation (changed 2026-12-18; was any of the foxABC, foxEYZ, Cyc2 cluster 1, sulfocyanin or pioA sub-rules,
  # each itself any one subunit: 203 MAGs, 191 of them FoxZ alone). Now the iron-oxidizing proteins themselves: Cyc2
  # cluster 1 (verified Fe oxidases, FeGenie), PioA, FoxE (the Fe-oxidizing cytochrome of FoxEYZ), or FoxA + FoxB
  # together (Sulfolobales Fox complex): about 2 MAGs. Dropped: FoxZ alone (putative transporter), FoxA or FoxB alone
  # (heme-copper oxidase-like; hits in Dormibacteria, Nitrososphaeria), sulfocyanin alone (4, Gemmatimonadetes).
  # Not used: Cyc2 clusters 2-3 (not validated; 134 MAGs for cluster 2), MtoA (close to Fe-reducing MtrA), Cyc1.
  rule(paste0(LITHO, "iron oxidation"),
       any_hit(c("Iron_cycling__Cyc2_repCluster1__Cyc2_repCluster1", "pioA", "Iron_cycling__FoxE__FoxE")) |
       all_hit(c("Iron_cycling__FoxA__FoxA", "Iron_cycling__FoxB__FoxB")), replace = TRUE),
  rule(paste0(LITHO, "arsenite oxidation"), any_hit("As_cycling__arxA__arxA")),
  # Mn(II) oxidation: Mn oxidase genes (K06324, K22348-K22350; mostly multicopper oxidase families). Renamed 2026-12-03
  # from "chemolithoautotrophy:Mn compounds as electron donor": these genes do not show energy conservation from Mn(II)
  # (Mn oxidation by them is mostly not energy-yielding), so the trait is a substrate transformation, not lithotrophy.
  # See README "Follow-up" on chemolithoautotrophic Mn oxidation.
  rule(paste0(SUB, "Mn(II) oxidation"), any_hit(paste0("Manganese_cycling__Manganese_oxidase_", c("K06324", "K22348", "K22349", "K22350"),
       "__", c("K06324", "K22348", "K22349", "K22350")))),
  # derived chemolithotrophy traits (added 2026-12-18): growth-relevant inorganic electron donor oxidation with or
  # without a CO2 fixation pathway. Donors (LITHO_GROWTH_DONORS) exclude trace-gas oxidation (atmospheric H2, aerobic
  # CO: mostly persistence energy for organoheterotrophs, reported by their own traits) and TsdA (thiosulfate to
  # tetrathionate only). Fixation: Calvin, 3HP/4HB, reductive acetyl-CoA, rTCA (carboxysome is not a pathway).
  # Must stay after every rule it uses.
  rule("Resource Use:Chemotrophy:chemolithotrophy:chemolithoautotrophy",
       any_hit(LITHO_GROWTH_DONORS) & any_hit(CO2_FIX_PATHWAYS)),
  rule("Resource Use:Chemotrophy:chemolithotrophy:chemolithoheterotrophy",
       any_hit(LITHO_GROWTH_DONORS) & !any_hit(CO2_FIX_PATHWAYS)),
  # ---- trace gases (added 2026-12-18) ----
  # atmospheric CH4 oxidation: curated pMMO (step 5) whose PmoA/B/C place in the USCalpha or USCgamma clades of the
  # step 7 CuMMO tree (pmo_usc, see step 4): high-affinity uptake of atmospheric CH4, the soil CH4 sink (12 of 15 PMO
  # MAGs, mostly Methylocella-like Beijerinckiaceae). PMO_RAW is the curated PMO column, renamed after the rules.
  rule(paste0(C1, "aerobic methane oxidation:atmospheric (USCalpha/USCgamma pMMO)"), has(PMO_RAW) & has("pmo_usc")),
  # N2O sink and source classes of denitrifiers: nosZ without NO reductase = non-denitrifying N2O reducers (net N2O
  # consumers); NO reductase without nosZ = truncated denitrifiers whose end product is N2O.
  rule(paste0(DEN, "N2O reduction without N2O production (nosZ, no nor)"),
       has(paste0(DEN, "nitrous oxide to nitrogen")) & !has(paste0(DEN, "nitric oxide to nitrous oxide"))),
  rule(paste0(DEN, "N2O production without N2O reduction (nor, no nosZ)"),
       has(paste0(DEN, "nitric oxide to nitrous oxide")) & !has(paste0(DEN, "nitrous oxide to nitrogen"))),
  # per-gas roll-ups (capacity to consume / produce each trace gas; a MAG can be both). Group 3 bidirectional
  # hydrogenases are in neither H2 roll-up (direction unknown). CO production: heme degradation only (see below).
  rule(paste0(TG, "H2:consumption"), any_hit(c(paste0(LITHO, c("H2 oxidation:atmospheric, high affinity",
       "H2 oxidation:aerobic, low affinity", "H2 oxidation:anaerobic respiratory")), paste0(ANR, "hydrogenotrophic methanogenesis")))),
  rule(paste0(TG, "H2:production"), any_hit(c("Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation:H2 production",
       "Resource Use:Chemotrophy:chemoorganoheterotrophy:energy-converting H2 evolution",
       "Resource Acquisition:Substrate assimilation:N compounds:nitrogen fixation"))),
  rule(paste0(TG, "CO:consumption"), any_hit(paste0(LITHO, c("CO oxidation:aerobic (form I CoxL)", "CO oxidation:anaerobic (Ni-CODH)")))),
  # phosphonate degradation (2026-12-18, signed off): complete C-P lyase core, phnG + phnH + phnI + phnJ (KOfam v6, Tier 2),
  # and >= 2 of phnK, phnL, phnM (phnM alone also hits other amidohydrolases). 268 MAGs carry all 7; requiring all 7 would
  # penalise MAGs missing one subunit through incompleteness. Phosphonates as a P source under phosphate limitation.
  rule(paste0(PCOMP, "phosphonate degradation (C-P bond cleavage)"),
       all_hit(CP_LYASE[c("G", "H", "I", "J")]) &
       ((has(CP_LYASE[["K"]]) + has(CP_LYASE[["L"]]) + has(CP_LYASE[["M"]])) >= 2)),
  # CH4 production from methylphosphonate (2026-12-18, signed off): C-P lyase (CP_LYASE, defined above), which releases
  # CH4 when the phosphonate is methylphosphonate. Kept apart from CH4:production (methanogenesis): an aerobic, substrate-
  # dependent source whose main role is P acquisition. Methylphosphonate synthase (MPnS, K18049) is not in the HMM sets.
  rule(paste0(TG, "CH4:production (methylphosphonate degradation)"), has(paste0(PCOMP, "phosphonate degradation (C-P bond cleavage)"))),
  # CO production (2026-12-18, signed off): a heme oxygenase that releases CO (KOfam v6, Tier 2: K00510 HO-1/HmuO,
  # K21480 PbsA1, K07215 HemO/PigA), i.e. CO as a by-product of heme degradation for iron. Not counted: K07226 HugZ/HutZ
  # (1,077 MAGs; a broad FMN-binding split-barrel family in which heme oxygenase activity is shown for few members) and
  # the non-CO heme oxygenases K07145 IsdG and K21481 MhuD (no NEON protein is hit by both a CO-releasing and a non-CO
  # model, so a per-genome hit is used). Potential only: flux probably small, and most soil CO is abiotic; Ni-acireductone
  # dioxygenase (methionine salvage, also releases CO) is not covered (Ni and Fe forms not separable by HMM).
  rule(paste0(TG, "CO:production (heme degradation)"), any_hit(c("Heme_degradation:CO-releasing_heme_oxygenase__hmuO__K00510",
       "Heme_degradation:CO-releasing_heme_oxygenase__pbsA1__K21480", "Heme_degradation:CO-releasing_heme_oxygenase__hemO__K07215"))),
  rule(paste0(TG, "CH4:consumption"), any_hit(c(PMO_RAW, paste0(C1, "anaerobic methane oxidation (reverse methanogenesis)")))),
  rule(paste0(TG, "CH4:production"), any_hit(paste0(ANR, c("hydrogenotrophic methanogenesis", "acetoclastic methanogenesis",
       paste0("methylotrophic methanogenesis:from ", c("methanethiol", "methanol", "monomethylamine", "dimethylamine", "trimethylamine")))))),
  rule(paste0(TG, "N2O:consumption"), has(paste0(DEN, "nitrous oxide to nitrogen"))),
  rule(paste0(TG, "N2O:production"), has(paste0(DEN, "nitric oxide to nitrous oxide"))),
  # atmospheric scavenging: any high-affinity uptake of a trace gas from air (1h H2, form I CO, USC CH4); form I CoxL
  # also occurs in carboxydotrophs growing on high CO
  rule(paste0(TG, "atmospheric trace-gas scavenging"), any_hit(c(paste0(LITHO, c("H2 oxidation:atmospheric, high affinity",
       "CO oxidation:aerobic (form I CoxL)")), paste0(C1, "aerobic methane oxidation:atmospheric (USCalpha/USCgamma pMMO)")))),
  # candidates for growth on air (atmospheric chemosynthesis, Ji et al. 2017): atmospheric H2 or aerobic CO oxidation
  # with a CO2 fixation pathway
  rule(paste0(TG, "trace-gas oxidation with CO2 fixation"), any_hit(paste0(LITHO, c("H2 oxidation:atmospheric, high affinity",
       "CO oxidation:aerobic (form I CoxL)"))) & any_hit(CO2_FIX_PATHWAYS))
)
