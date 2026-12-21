#########
### ecosys functional guilds for all 12,898 pooled genomes (pooled_bins_comp50cont25_wneoncoassembly).
### Rewritten from scripts/archive/define_guilds_forecosys.R (NEON-only, 907 genomes) with the same
### guild rules, applied to the current trait table:
###   - traits : data/bins2traits_final.txt (microtrait + updated/custom trait definitions from
###              prepare_analysis_inputs_traits.R)
###   - genes  : microtrait hmm_matrix (mcrA/B/G for methanogenesis; selected genes kept for checking)
###   - rules  : microtrait rule_matrix (selected rules kept for checking)
### Trait groups come from select_traitsrulesgenes() in scripts/misc.R, except two groups whose
### microtrait trait names were replaced in bins2traits_final.txt (see trait_groups below).
### No genome is dropped; CheckM quality, pass flags and dRep-winner status are added as columns.
### Output: results/ecosys_guilds/genome2ecosysguilds.tsv, ecosysguilds_summary.tsv
#########
suppressPackageStartupMessages({
  library(dplyr)
})
base = "/Users/ukaraoz/Work/EastRiver/synthesis"
repo = file.path(base, "scripts/neon_manuscript")
data_dir = file.path(repo, "data")
out_dir = file.path(repo, "results/ecosys_guilds")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(base, "scripts/misc.R"))   # select_traitsrulesgenes()

taxonomy_cols = c("classification", "domain", "phylum", "class", "order", "family", "genus", "species")
microtrait_dir = file.path(data_dir, "microtrait_pooled_bins_comp50cont25_wneoncoassembly")
read_tsv = function(f) read.table(f, header = TRUE, sep = "\t", check.names = FALSE, quote = "", comment.char = "") %>% tibble::as_tibble()

########################
# 0. ECOSYS guild key
#    ECOSYS identifies a microbial guild only by indices: N (functional type) and K (organic-matter
#    complex; heterotrophs K = 0-4 = woody litter, non-woody litter, manure, POC, humus; autotrophs K = 5).
#    Names are taken verbatim from the comments that label the code branches in
#    https://github.com/jinyun1tang/ECOSYS f77src/ecosys_core/nitro.f (commit 50573b6f, 2025-07-16):
#      L697  "N=(1)OBLIGATE AEROBES,(2)FACULTATIVE ANAEROBES,(3)FUNGI (6)N2 FIXERS"  -> IF(N.LE.3.OR.N.EQ.6)
#      L782  "N=(4)ACETOGENIC FERMENTERS (7) ACETOGENIC N2 FIXERS"                   -> ELSEIF(N.EQ.4.OR.N.EQ.7)
#      L849  "ENERGY YIELD FROM ACETOTROPHIC METHANOGENESIS"                         -> ELSEIF(N.EQ.5)
#      L909-910 "N=(1) NH4 OXIDIZERS (2) NO2 OXIDIZERS,(3) CH4 OXIDIZERS, (5) H2TROPHIC METHANOGENS" -> ELSEIF(K.EQ.5)
#      L1413 "HETEROTROPHIC DENITRIFICATION" (K<=4, N=2); L2111 "N2 FIXATION: N=(6) AEROBIC, (7) ANAEROBIC"
#    The same guild structure is in the ecosys copy used by Li et al. 2025 (Zenodo 10.5281/zenodo.14219121).
#    microtrait_group = functional group in Li et al. 2025, Supplementary Data File 2 (mapping rules by microTrait);
#    guild_column = the 0/1 column this script writes for that guild (filled step by step).
########################
ecosys_guild_key = tibble::tribble(
  ~guild_id, ~ecosys_complex, ~ecosys_K, ~ecosys_N, ~ecosys_name,             ~nitro_f_lines,    ~microtrait_group,                 ~guild_column,
  "H1",      "heterotroph",   "0-4",     1L,        "obligate aerobes",       "L696-700",        "heterotroph",                     "guild_H1_obligate_aerobes",
  "H2",      "heterotroph",   "0-4",     2L,        "facultative anaerobes",  "L697; L1413",     "denitrification",                 "guild_H2_facultative_anaerobes",
  "H3",      "heterotroph",   "0-4",     3L,        "fungi",                  "L697",            NA,                                NA,
  "H4",      "heterotroph",   "0-4",     4L,        "acetogenic fermenters",  "L781-792",        NA,                                "guild_H4_acetogenic_fermenters",
  "H5",      "heterotroph",   "0-4",     5L,        "acetotrophic methanogens","L849-861",       "acetoclastic methanogenesis",     "guild_H5_acetotrophic_methanogens",
  "H6",      "heterotroph",   "0-4",     6L,        "aerobic N2 fixers",      "L698; L2111",     "aerobic diazotroph",              "guild_H6_aerobic_N2_fixers",
  "H7",      "heterotroph",   "0-4",     7L,        "anaerobic (acetogenic) N2 fixers", "L782; L2111", "anaerobic diazotroph",      "guild_H7_anaerobic_N2_fixers",
  "A1",      "autotroph",     "5",       1L,        "NH4 oxidizers",          "L909-916; L1635", "ammonia oxidation",               "guild_A1_NH4_oxidizers",
  "A2",      "autotroph",     "5",       2L,        "NO2 oxidizers",          "L909-910; L1015", "nitrite oxidation",               "guild_A2_NO2_oxidizers",
  "A3",      "autotroph",     "5",       3L,        "CH4 oxidizers",          "L909-910; L1126", "methane oxidation",               "guild_A3_CH4_oxidizers",
  "A5",      "autotroph",     "5",       5L,        "H2-trophic methanogens", "L909-910; L1093", "hydrogenotrophic methanogenesis", "guild_A5_H2trophic_methanogens")
# autotroph N = 4 is not used in nitro.f; Li et al. building blocks "ETC" and "nitrogen fixation" are not guilds
#
# H4 acetogenic fermenters as coded in nitro.f (GitHub 50573b6f; shares the branch with H7 anaerobic N2 fixers):
#   - substrate DOC (OQC of complex K), not acetate (FGOCP = 1, FGOAP = 0)
#   - rate (L821-825): RGOMP = min(RGOFZ, RGOFX)
#       RGOFZ = VMXF * FCNP * WFNG * OMA * [DOC/(DOC + OQKM)] * OXYI * TFNX   (kinetic, O2-inhibited)
#       RGOFX = OQC * FOQC * ECHZ                                               (substrate supply cap)
#   - O2: no O2 uptake (ROXYM = 0, L832); inhibition OXYI = 1 - 1/(1 + exp(2.5 - [O2]aq)) (L256),
#     i.e. ~0.92 at 0, 0.5 at 2.5 g O2 m-3, ~0 above ~6 g O2 m-3
#   - thermodynamics (L793-800): growth efficiency ECHZ = 1/(1 + max(0, GCHX - GHAX)/EOMF), with
#     GHAX = H2 term (GH2X = RT ln((H2/H2KI)^4), L481) + acetate term (RT ln((acetate/OAKI)^2)):
#     accumulating H2 and acetate lower the energy available for growth
#   - products (L1382-1393): CO2 = 0.333, acetate = 0.667 (added to the complex's acetate pool OQA, L3124),
#     H2 = 0.111 x respired C (K <= 4) -> glucose -> 2 acetate + 2 CO2 + 4 H2 stoichiometry
#   - parameters (GitHub / Li et al. Zenodo copy): VMXF 0.125 / 0.10 g C g-1 C h-1, EOMF 75 / 25 kJ g-1 C,
#     GCHX 4.5 kJ g-1 C, OQKM 12 g C m-3, OAKI 12 g C m-3, H2KI 1.0 g H m-3;
#     initial share of heterotroph biomass OMCF(4) = 0.20 / 0.0125 (starts.f)
write.table(ecosys_guild_key, file.path(out_dir, "ecosys_guild_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

########################
# 1. inputs (all 12,898 genomes)
########################
traits = read_tsv(file.path(data_dir, "bins2traits_final.txt"))
hmm = read_tsv(file.path(microtrait_dir, "hmm_matrix.txt"))
rules = read_tsv(file.path(microtrait_dir, "rule_matrix.txt"))
growth = read_tsv(file.path(microtrait_dir, "trait_matrixatgranularity3.txt")) %>%
  dplyr::select(id, genome_length, mingentime, optimumT)
checkm = read_tsv(file.path(data_dir, "pooled_bins_checkm.tsv")) %>%
  dplyr::select(genome, completeness, contamination, passes_comp50cont25, passes_comp50cont10)
drep_winners = sub("\\.fa$", "", read.csv(file.path(data_dir, "drep_data_tables/Wdb.csv"))$genome)
stopifnot(nrow(traits) == 12898, setequal(traits$id, hmm$id), setequal(traits$id, rules$id),
          setequal(traits$id, growth$id), setequal(traits$id, checkm$genome))

########################
# 2. trait / rule / gene groups
########################
sel = select_traitsrulesgenes()
trait_groups = sel[c("ETC_traits", "heterotrophic_traits", "fermentation_traits", "NH4_NO2_oxidation_traits",
                     "nitrogenfixation_traits", "acetoclasticmethanogenesis_traits", "hydrogenotrophicmethanogenesis_traits")]
# microtrait names replaced in bins2traits_final.txt (prepare_analysis_inputs_traits.R):
#   "denitrification to nitrite / nitric oxide / nitrous oxide / nitrogen" -> per-step traits
#   "methanotrophy:methane oxidation pathway" -> "aerobic methane oxidation pathway" (curated amo/pmo calls)
#   "methanotrophy:methanol oxidation pathway" -> split into calcium (mxa) and lanthanide (xoxF)
dn = "Resource Use:Chemotrophy:chemolithoheterotrophy:anaerobic respiration:N (denitrification):"
mt = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:"
trait_groups$denitrification_traits = paste0(dn, c("denitrification nitrate to nitrite", "denitrification nitrite to nitric oxide",
                                                   "denitrification nitric oxide to nitrous oxide", "denitrification nitrous oxide to nitrogen"))
trait_groups$methanemethanoloxidation_traits = paste0(mt, c("aerobic methane oxidation pathway",
                                                            "methanol oxidation pathway calcium", "methanol oxidation pathway lanthanide"))
missing = setdiff(unlist(trait_groups), colnames(traits))
if(length(missing)) stop("traits not in bins2traits_final.txt: ", paste(missing, collapse = "; "))
select_traits = unique(unlist(trait_groups))
select_rules = unique(sel$select_rules)
select_genes = unique(sel$select_genes)
stopifnot(all(select_rules %in% colnames(rules)), all(select_genes %in% colnames(hmm)))

########################
# 3. guild calls (same rules as the archived script); 1 = guild member
########################
any1 = function(df, cols) as.integer(rowSums(as.matrix(df[cols]) == 1) > 0)
# some names are both a gene (hmm) and a rule (e.g. ylnA): prefix the columns to keep them apart
gene_cols = paste0("gene:", select_genes)
rule_cols = paste0("rule:", select_rules)
g = traits %>%
  dplyr::select(id, dplyr::all_of(taxonomy_cols), dplyr::all_of(select_traits)) %>%
  dplyr::left_join(hmm %>% dplyr::select(id, dplyr::all_of(select_genes)) %>% dplyr::rename_with(~ paste0("gene:", .x), -id), by = "id") %>%
  dplyr::left_join(rules %>% dplyr::select(id, dplyr::all_of(select_rules)) %>% dplyr::rename_with(~ paste0("rule:", .x), -id), by = "id")
has_mcr = any1(g, c("gene:mcrA", "gene:mcrB", "gene:mcrG"))
nfix = any1(g, trait_groups$nitrogenfixation_traits)
etc = any1(g, trait_groups$ETC_traits)
heterotroph = any1(g, trait_groups$heterotrophic_traits)
guilds = tibble::tibble(
  id = g$id,
  ETC = etc,
  heterotroph = heterotroph,
  fermentation = any1(g, trait_groups$fermentation_traits),
  denitrification = any1(g, trait_groups$denitrification_traits),
  ammonia_oxidation = any1(g, trait_groups$NH4_NO2_oxidation_traits[1]),
  nitrite_oxidation = any1(g, trait_groups$NH4_NO2_oxidation_traits[2]),
  nitrogenfixation = nfix,
  aerobic_diazotroph = as.integer(nfix == 1 & etc == 1),
  anaerobic_diazotroph = as.integer(nfix == 1 & etc == 0),
  # as in the archive: methane oxidation pathway (now: aerobic methane oxidation, curated pmo/amo) and an ETC
  methane_oxidation = as.integer(g[[trait_groups$methanemethanoloxidation_traits[1]]] == 1 & etc == 1),
  acetoclastic_methanogenesis = as.integer(g[[trait_groups$acetoclasticmethanogenesis_traits]] == 1 & has_mcr == 1),
  hydrogenotrophic_methanogenesis = as.integer(g[[trait_groups$hydrogenotrophicmethanogenesis_traits]] == 1 & has_mcr == 1),
  noETC = as.integer(etc == 0),
  heterotroph_withETC = as.integer(heterotroph == 1 & etc == 1))

########################
# 3b. H1 (ECOSYS heterotroph N = 1): heterotrophy core, built from microTrait rules (rule_matrix)
#     and HMMs (hmm_matrix) that exist today. `heterotroph` above = Li et al. 2025 definition
#     (any of 12 microTrait "simple compound degradation" rules), kept for comparison.
#     Changes vs Li et al.:
#       - EMP and ED no longer require the glucose phosphorylation step (glucokinase in the microTrait
#         rules): they start at G6P. The step is still reported (hcore:glucose_phosphorylation =
#         glucokinase | glucose PTS; hexokinase hk is not in this run's hmm_matrix)
#       + EMP adds the two steps the microTrait rule skips: F16BP->DHAP+G3P (aldolase), DHAP<->G3P (tpi)
#       ~ maltose: (malQ | jgt) only together with a maltose-specific uptake system
#         (malEFG | thuEFG | ganOPQ | malEIIB+malEIIC | malY); malK and malglcEIIB/C are shared with
#         other sugars and not used; no HMMs exist for malZ, mapA/pgmB, malP or glvA
#       - trehalose (treS1, trehalose synthase) and mannose (manA, also biosynthetic) moved to
#         heterotrophy_weak, together with the Li et al. maltose rule (malQ | jgt without uptake)
#       ~ fructose: scrK | (fruK & fructose PTS EIIB or EIIC)   [Li et al. / microTrait: scrK | fruK]
#           - scrK (K00847, fructokinase, EC 2.7.1.4) = fructose -> fructose-6-P, the catabolic step for free
#             fructose; kept as sufficient. No fructose-specific uptake required: free fructose can enter via
#             general sugar transporters, and requiring PTS/frcABC uptake would leave 2.9% of winners.
#             Its usual sucrose/fructan context cannot be checked (no invertase scrB/sacA K01193, sucrose
#             phosphorylase K00690 or fructanase HMMs; sucrose PTS scrEIIA/B/C <= 0.1% of winners).
#           - fruK (K00882, 1-phosphofructokinase, EC 2.7.1.56) = fructose-1-P -> fructose-1,6-bisP; its
#             substrate comes from the fructose PTS, so it counts only with fru1EIIB (K02769) or
#             fru1EIIC (K02770). fru1EIIA (K02768) alone does not count: the EIIA-Fru family includes the
#             nitrogen-regulatory PtsN (EIIA-Ntr), and 7.5% of winners have EIIA without EIIB/C.
#             (The microTrait rule label 'fructose->fructose6P' is wrong for fruK.)
#       = galactose, galacturonate, glucuronate, fucose, glycerol, resorcinol unchanged
########################
rule01 = function(x) { stopifnot(all(x %in% colnames(rules))); as.matrix(rules[x]) > 0 }
hmm01 = function(x) { stopifnot(all(x %in% colnames(hmm))); as.matrix(hmm[x]) > 0 }
all_of01 = function(m) as.integer(rowSums(m) == ncol(m))
any_of01 = function(m) as.integer(rowSums(m) > 0)
stopifnot(identical(rules$id, hmm$id), identical(rules$id, guilds$id))

# hexokinase (hk, K00844) is in microTrait ST2 but not in this run's hmm_matrix (not used by any rule),
# so glucose phosphorylation = glucokinase | glucose PTS for now
glucose_phosphorylation = any_of01(rule01(c("glucose->G6P", "glc-1_full")))
emp_steps = c("G6P<->F6P", "F6P->F16BP", "F16BP->DHAP+G3P", "DHAP<->G3P",
              "G3P<->PGAP", "PGAP<->3PG", "3PG<->2PG", "2PG<->PEP", "PEP->pyruvate")
ed_steps = c("G6P->6PGL", "6PGL->6PG", "6PG->KDPG", "KDPG->pyruvate+G3P")
maltose_uptake = any_of01(cbind(all_of01(hmm01(c("malE", "malF", "malG"))), all_of01(hmm01(c("thuE", "thuF", "thuG"))),
                                all_of01(hmm01(c("ganO", "ganP", "ganQ"))), all_of01(hmm01(c("malEIIB", "malEIIC"))),
                                hmm01("malY")))
glucanotransferase = any_of01(hmm01(c("malQ", "jgt")))
fructose_pts_BC = any_of01(hmm01(c("fru1EIIB", "fru1EIIC")))   # fructose PTS EIIB | EIIC (not EIIA, see above)
fructose_core = any_of01(cbind(hmm01("scrK"), hmm01("fruK") & fructose_pts_BC == 1))
hcore = tibble::tibble(
  `hcore:glucose_phosphorylation` = glucose_phosphorylation,
  # EMP / ED = capacity to run glycolysis from G6P, whatever sugar feeds it; the glucose
  # phosphorylation step is reported but not required (requiring it, i.e. glucokinase in practice,
  # removed ~1/4 of genomes with a complete downstream EMP)
  `hcore:EMP` = all_of01(rule01(emp_steps)),
  `hcore:ED` = all_of01(rule01(ed_steps)),
  `hcore:maltose_uptake` = maltose_uptake,
  `hcore:maltose` = as.integer(maltose_uptake == 1 & glucanotransferase == 1),
  `hcore:galactose` = all_of01(rule01("galactose degradation")),
  `hcore:galacturonate` = all_of01(rule01("galacturonate degradation")),
  `hcore:glucuronate` = all_of01(rule01("glucuronate degradation")),
  `hcore:fucose` = all_of01(rule01("fucose degradation")),
  `hcore:fructose` = fructose_core,
  `hcore:glycerol` = all_of01(rule01("glycerol degradation")),
  `hcore:resorcinol` = all_of01(rule01("resorcinol degradation")),
  `hweak:maltose_LiEtAl` = glucanotransferase,
  `hweak:trehalose` = all_of01(rule01("trehalose degradation")),
  `hweak:mannose` = all_of01(rule01("mannose degradation")))
core_parts = c("hcore:EMP", "hcore:ED", "hcore:maltose", "hcore:galactose", "hcore:galacturonate", "hcore:glucuronate",
               "hcore:fucose", "hcore:fructose", "hcore:glycerol", "hcore:resorcinol")
guilds = guilds %>%
  dplyr::mutate(heterotrophy_core = any_of01(as.matrix(hcore[core_parts]) == 1),
                heterotrophy_weak = any_of01(as.matrix(hcore[grep("^hweak:", colnames(hcore))]) == 1))
hcore_cols = colnames(hcore)
guilds = dplyr::bind_cols(guilds, hcore)

########################
# 3c. H1 obligate aerobes = heterotrophy_core & terminal O2 reductase
#     ECOSYS N = 1 respires DOC with O2 only (nitro.f: respiration scaled by O2 supply WFN, L1340/L1372;
#     zero without O2), so the aerobic marker is a terminal oxidase (complex IV), not "any ETC complex":
#     complexes I-III also occur in anaerobes. Replaces Li et al.'s 'ETC' (any of 7 rules incl. complex I
#     nuo_and, II, III) and our bins2traits ETC guild (any subunit of I-IV).
#       terminal_oxidase = heme-copper: cyoABC (bo3) | coxABC (aa3) | qoxABC (aa3-600) | ccoNOP (cbb3)
#                          | bd oxidase: cydA & cydB  (microTrait rule cytochromebd_and; not in Li et al.'s ETC)
#     Two variants (both written):
#       H1_obligate_aerobes            = heterotrophy_core & terminal_oxidase              [DEFAULT]
#       H1_obligate_aerobes_exclusive  = ... & not H2 & not H6 & not H7, as separate ECOSYS populations;
#                                        computed in 5e, after H6/H7 are defined
#     h1_exclusive = TRUE makes the exclusive variant the `H1` guild column (set in 5e; `H1` is provisionally
#     H1_obligate_aerobes until then). See 5e also for the bd-oxidase exclusivity option (H1 vs H4).
########################
h1_exclusive = FALSE
heme_copper_rules = c("cytochromeoubiquinol_and", "cytochromec_and", "cytochromeaa3600menaquinol_and", "cytochromeccbb3oxidase_and")
tox = tibble::tibble(`tox:heme_copper` = any_of01(rule01(heme_copper_rules)),
                     `tox:bd` = all_of01(rule01("cytochromebd_and")))
tox$terminal_oxidase = as.integer(tox$`tox:heme_copper` == 1 | tox$`tox:bd` == 1)
guilds = dplyr::bind_cols(guilds, tox) %>%
  dplyr::mutate(H1_obligate_aerobes = as.integer(heterotrophy_core == 1 & terminal_oxidase == 1))
hcore_cols = c(hcore_cols, "tox:heme_copper", "tox:bd")

########################
# 3d. H2 facultative anaerobes (denitrifiers) = heterotrophy_core & terminal_oxidase & >= 1 denitrification step
#     ECOSYS N = 2 (nitro.f L1413-1633) is a heterotroph that respires O2 (same O2 block as N = 1) and passes
#     electrons O2 cannot accept (ROXYD = ROXYM - ROXYO, L1455) to NO3- -> NO2- (L1436), NO2- -> N2O (L1512;
#     nitrite + NO reduction lumped) and N2O -> N2 (L1579), one population doing the whole chain.
#     In genomes denitrification is modular (winners: 21.8% have exactly 1 step, 3.2% >= 2, 0.0% all 4), so
#     >= 1 respiratory NOx-reduction step is required, with heterotrophy and O2 respiration (terminal oxidase).
#     Steps (microTrait rules / HMMs):
#       NO2- -> NO   : nirS | nirK                          ('nitrite->nitricoxide_partial')
#       NO   -> N2O  : norB | norC | norV | norW            ('nitricoxide->nitrousoxide_partial'); norB alone
#                      counts, so quinol-NOR (no NorC) is included (microTrait 'norBC_and' needs norC)
#       N2O  -> N2   : nosZ                                 ('nitrousoxide->dinitrogen')
#       NO3- -> NO2- : two options (both written; h2_nitrate = "complete" is the DEFAULT):
#         "complete"  : (narG & narH & narI_dsrM) | (napA & napB)  ('nitrate->nitrite_dissimilatory_full')
#         "catalytic" : narG | napA (catalytic subunits; tolerates MAGs missing a subunit)
#       bins2traits_final uses any single subunit (narG|narH|narI_dsrM|napA|napB) for NO3- -> NO2-: not used,
#       because narI_dsrM also matches DsrM (39% of winners with narI_dsrM as the only nitrate-reductase hit
#       have dsrA/dsrB). The other three steps are the same as in bins2traits_final.
#     Li et al. 'denitrification' (microTrait trait) = narGHI | napAB | norBC (its 'nitrate->nitrousoxide_complete'
#     rule uses | where & is meant), i.e. mainly nitrate respiration; kept as `denitrification` for comparison.
########################
h2_nitrate = "complete"
dnf = tibble::tibble(
  `dnf:NO3_NO2_complete` = all_of01(rule01("nitrate->nitrite_dissimilatory_full")),
  `dnf:NO3_NO2_catalytic` = any_of01(hmm01(c("narG", "napA"))),
  `dnf:NO2_NO` = all_of01(rule01("nitrite->nitricoxide_partial")),
  `dnf:NO_N2O` = all_of01(rule01("nitricoxide->nitrousoxide_partial")),
  `dnf:N2O_N2` = all_of01(rule01("nitrousoxide->dinitrogen")))
later_steps = as.matrix(dnf[c("dnf:NO2_NO", "dnf:NO_N2O", "dnf:N2O_N2")]) == 1
dnf$`dnf:nsteps_complete` = as.integer(dnf$`dnf:NO3_NO2_complete` + rowSums(later_steps))
dnf$`dnf:nsteps_catalytic` = as.integer(dnf$`dnf:NO3_NO2_catalytic` + rowSums(later_steps))
guilds = dplyr::bind_cols(guilds, dnf) %>%
  dplyr::mutate(H2_facultative_anaerobes = as.integer(heterotrophy_core == 1 & terminal_oxidase == 1 & `dnf:nsteps_complete` >= 1),
                H2_facultative_anaerobes_catalyticNO3 = as.integer(heterotrophy_core == 1 & terminal_oxidase == 1 & `dnf:nsteps_catalytic` >= 1),
                guild_H2_facultative_anaerobes = if (h2_nitrate == "catalytic") H2_facultative_anaerobes_catalyticNO3 else H2_facultative_anaerobes,
                guild_H1_obligate_aerobes = H1_obligate_aerobes)   # provisional; final H1 (exclusive / bd-oxidase options) is set in 5e
hcore_cols = c(hcore_cols, colnames(dnf))
wn = guilds$id %in% drep_winners
pw = function(v) 100 * mean(v[wn] == 1)
message(sprintf("winners: terminal oxidase %.1f%% (heme-copper %.1f%%, bd %.1f%%, bd only %.1f%%)",
                pw(guilds$terminal_oxidase), pw(guilds$`tox:heme_copper`), pw(guilds$`tox:bd`),
                pw(guilds$`tox:bd` == 1 & guilds$`tox:heme_copper` == 0)))
message(sprintf("winners: >=1 denitrification step %.1f%% (complete NO3) / %.1f%% (catalytic NO3); H2 %.1f%% (complete) / %.1f%% (catalytic); H2 = %s",
                pw(guilds$`dnf:nsteps_complete` >= 1), pw(guilds$`dnf:nsteps_catalytic` >= 1),
                pw(guilds$H2_facultative_anaerobes), pw(guilds$H2_facultative_anaerobes_catalyticNO3), h2_nitrate))
message(sprintf("winners: H1 %.1f%%; H1 & H2 overlap %.1f%%",
                pw(guilds$H1_obligate_aerobes), pw(guilds$H1_obligate_aerobes == 1 & guilds$guild_H2_facultative_anaerobes == 1)))

########################
# 4. Autotroph guilds A1-A3 (defined before H4-H7, whose not-autotroph exclusion uses them)
########################
# additional-HMM table (METABOLIC HMMs and others; data/additional_hmms/bins2additionaltraits.txt) and GTDB family
addhmm = read_tsv(file.path(data_dir, "additional_hmms/bins2additionaltraits.txt"))
addhmm = addhmm[match(guilds$id, addhmm$id), ]
stopifnot(identical(addhmm$id, guilds$id))
add01 = function(x) { stopifnot(all(x %in% colnames(addhmm))); as.matrix(addhmm[x]) > 0 }
stopifnot(identical(traits$id, guilds$id))
family = traits$family

########################
# 4a. A1 ammonia (NH4) oxidizers
#     ECOSYS autotroph N = 1 (nitro.f L912-1003): aerobic NH3 -> NO2- chemolithoautotroph; fixes CO2 (ECNH), limited by
#     NH4+ (Km ZHKM), aqueous CO2, temperature and water; O2 demand = respiration + 3.43 g O2 per g N oxidized
#     (L1001-1002); suppressed by nitrification inhibitors (ZNFN0). When O2 is short, unmet O2 demand is met by NO2- ->
#     N2O reduction (nitrifier denitrification, L1659-1700), so A1 is also an N2O source.
#     Gene signature: ammonia monooxygenase (amoABC) + CO2 fixation; nirK is a bonus (nitrifier denitrification).
#     Base call = `ammonia_oxidation` (section 3) = bins2traits trait "aerobic ammonia oxidation", which is the curated
#       amo/pmo split in data/bin2amopmo.txt (swapped in by prepare_analysis_inputs_traits.R). amoA/pmoA (K10944-6) are
#       one HMM family, so the split is needed: winners 260 amo-called (162 Nitrososphaeraceae, 35 Nitrosopumilaceae,
#       63 Nitrospiraceae = comammox), none also methane oxidizer; pmo-type hits (Methylomonadaceae, Beijerinckiaceae,
#       CALGFH01, Binataceae, ...) go to methane oxidation.
#     A gene rule from microTrait would fail for AOA: archaeal amoB is too divergent for the HMM (4 of 197 AOA), so
#       pmoamoABC_and (71 winners) or "ammonia oxidation to nitrite_full" (amoABC & hao, 12) miss almost all AOA (AOA
#       also lack hao). The curated call is the base.
#     Misses (winners): 22 AOA (15 Nitrososphaeraceae, 7 Nitrosopumilaceae) without an amo call, lower completeness
#       (median 59-72% vs 82-87%); 2 Nitrosomonadaceae AOB (Nitrosospira 94%, VFJL01 97% complete) with no amo hit at
#       all, likely because the 2-3 near-identical amoCAB copies of AOB break assembly/binning.
#       A1 = curated aerobic ammonia oxidation                                   [DEFAULT; 260 winners]
#       a1_taxonomy_rescue = TRUE: + genomes in Nitrososphaeraceae, Nitrosopumilaceae, Nitrosomonadaceae or
#            Nitrosococcaceae without an amo call (+24 winners). Nitrospiraceae without amo are NOT rescued: taxonomy
#            cannot tell comammox from canonical NO2 oxidizers, and the latter belong to A2.
#     Comammox Nitrospira (amo-called Nitrospiraceae; 46 of 63 also have nxrA) do NH3 -> NO3-, but ECOSYS splits the
#       two steps into A1 and A2. They are always in A1; comammox_guild = "A1" [DEFAULT] keeps them out of A2,
#       "both" also puts them in A2 (applied when A2 is defined).
#     Reported: a1:AOA, a1:AOB, a1:comammox (by family), a1:nirK (nitrifier-denitrification potential; 57 of 197 AOA,
#       45 of 63 comammox; norB essentially absent), a1:rescued.
#     CO2 fixation is NOT required (reported only): a1:co2_fixation = the lineage-appropriate pathway:
#       AOA (Nitrososphaeraceae, Nitrosopumilaceae) -> 3HP/4HB trait; Nitrospiraceae (comammox) -> aclA | aclB (rTCA);
#       Nitrosomonadaceae/Nitrosococcaceae (AOB) and all other genomes -> Calvin cycle | 3HP/4HB | aclA | aclB.
#       Winners: 198 of 260 A1 (AOA 160/197, comammox 38/63). Missing calls are most likely MAG incompleteness (few
#       3HP/4HB markers; single aclA/aclB genes), so requiring it would drop true ammonia oxidizers. The bins2traits
#       "reductive citric acid pathway" trait is not used: it also counts any single PFOR subunit (porA/B/D/G).
########################
a1_taxonomy_rescue = FALSE
comammox_guild = "A1"
aoa_fam = grepl("__(Nitrososphaeraceae|Nitrosopumilaceae)$", family)
aob_fam = grepl("__(Nitrosomonadaceae|Nitrosococcaceae)$", family)
a1 = tibble::tibble(
  `a1:amo_curated` = as.integer(guilds$ammonia_oxidation == 1),
  `a1:AOA` = as.integer(guilds$ammonia_oxidation == 1 & aoa_fam),
  `a1:AOB` = as.integer(guilds$ammonia_oxidation == 1 & aob_fam),
  `a1:comammox` = as.integer(guilds$ammonia_oxidation == 1 & grepl("__Nitrospiraceae$", family)),
  `a1:rescued` = as.integer(guilds$ammonia_oxidation == 0 & (aoa_fam | aob_fam)),
  `a1:nirK` = any_of01(hmm01("nirK")))
cf = "Resource Acquisition:Substrate assimilation:C1 compounds:CO2 fixation:"
calvin = traits[[paste0(cf, "Calvin Cycle")]] == 1
hp4hb = traits[[paste0(cf, "3-hydroxypropionate/4-hydroxybutyrate pathway")]] == 1
aclab = any_of01(hmm01(c("aclA", "aclB"))) == 1
nitrospira_fam = grepl("__Nitrospiraceae$", family)
a1$`a1:co2_fixation` = as.integer(ifelse(aoa_fam, hp4hb, ifelse(nitrospira_fam, aclab, calvin | hp4hb | aclab)))
guilds = dplyr::bind_cols(guilds, a1) %>%
  dplyr::mutate(A1_ammonia_oxidizers = `a1:amo_curated`,
                A1_with_taxonomy_rescue = as.integer(`a1:amo_curated` == 1 | `a1:rescued` == 1),
                guild_A1_NH4_oxidizers = if (a1_taxonomy_rescue) A1_with_taxonomy_rescue else A1_ammonia_oxidizers)
hcore_cols = unique(c(hcore_cols, colnames(a1)))
message(sprintf("winners: A1 with lineage-appropriate CO2 fixation (a1:co2_fixation) %d of %d (AOA %d/%d, comammox %d/%d)",
                sum(guilds$guild_A1_NH4_oxidizers[wn] == 1 & guilds$`a1:co2_fixation`[wn] == 1), sum(guilds$guild_A1_NH4_oxidizers[wn] == 1),
                sum(guilds$`a1:AOA`[wn] == 1 & guilds$`a1:co2_fixation`[wn] == 1), sum(guilds$`a1:AOA`[wn] == 1),
                sum(guilds$`a1:comammox`[wn] == 1 & guilds$`a1:co2_fixation`[wn] == 1), sum(guilds$`a1:comammox`[wn] == 1)))
message(sprintf("winners: A1 %d (%s); curated %d (AOA %d, AOB %d, comammox %d; other %d); with taxonomy rescue %d (+%d); A1 with nirK %d; comammox_guild = %s",
                sum(guilds$guild_A1_NH4_oxidizers[wn] == 1), if (a1_taxonomy_rescue) "with taxonomy rescue" else "curated amo",
                sum(guilds$A1_ammonia_oxidizers[wn] == 1), sum(guilds$`a1:AOA`[wn] == 1), sum(guilds$`a1:AOB`[wn] == 1),
                sum(guilds$`a1:comammox`[wn] == 1),
                sum(guilds$A1_ammonia_oxidizers[wn] == 1 & guilds$`a1:AOA`[wn] == 0 & guilds$`a1:AOB`[wn] == 0 & guilds$`a1:comammox`[wn] == 0),
                sum(guilds$A1_with_taxonomy_rescue[wn] == 1), sum(guilds$`a1:rescued`[wn] == 1),
                sum(guilds$guild_A1_NH4_oxidizers[wn] == 1 & guilds$`a1:nirK`[wn] == 1), comammox_guild))

########################
# 4b. A2 nitrite (NO2) oxidizers
#     ECOSYS autotroph N = 2 (nitro.f L1015-1080): aerobic NO2- -> NO3- chemolithoautotroph, same structure as A1 with
#     NO2- in place of NH4+: VMXA = VMXN * TFNG * FCNP * XCO2 * OMA, Michaelis-Menten on NO2- (ZNKM = 1.4 g N m-3), capped
#     by its share of the NO2- pool (competing with denitrifiers and nitrifier denitrification); low CO2-to-biomass
#     efficiency ECNO = 0.10 (A1: 0.30); O2 demand = respiration + 1.14 g O2 per g N (L1078-1079), scaled by O2 supply
#     (WFN), so no activity without O2; no alternative electron acceptor. Feeds on NO2- produced by A1.
#     Gene signature: nitrite oxidoreductase (NXR, nxrAB) + CO2 fixation + aerobic respiration.
#     Previous call `nitrite_oxidation` = METABOLIC nxrA | nxrB (replaces microTrait's narG/narH call in
#       prepare_analysis_inputs_traits.R): 372 winners in 86 families / 22 phyla. NXR belongs to the same enzyme family
#       as nitrate reductase and other related enzymes, so the HMMs hit much more than nitrite oxidizers: Nitrospiraceae 86
#       (55 comammox + 31 canonical Nitrospira), UBA9968 (Desulfobacterota) 42 (no CO2-fixation marker), Methylomirabilaceae
#       (NC10; nitrite-dependent anaerobic methane oxidizers that REDUCE NO2-) 30, NS-4 (Nitrospirota) 25, CSP1-6 and other
#       Methylomirabilota ~35, ~80 more families with 1-5 each.
#     No other canonical NOB genus is in the winners (no Nitrobacter in Xanthobacteraceae, no Nitrotoga in
#       Gallionellaceae, no Nitrococcus, Nitrolancea or Nitrospina), so known NOB here = Nitrospira. As for H5, genes
#       cannot separate nitrite oxidation from nitrate/nitrite reduction; Nitrospiraceae is the only family where NXR
#       certainly means nitrite oxidation:
#       A2 = (nxrA | nxrB) & family Nitrospiraceae & not comammox (a1:comammox)  [DEFAULT; 31 winners]
#            comammox_guild = "both" (section 4a) also puts nxr-carrying comammox in A2 (+55)
#       a2_putative = TRUE: + putative NOB outside Nitrospiraceae: nxrA & nxrB & CO2 fixation (Calvin | aclA/aclB |
#            3HP/4HB) & terminal oxidase & not methane oxidizer (+27: JAHFRG01 7, NS-4 6, Methylomirabilaceae 5,
#            2-02-FULL-66-22 3, 6 single families). NS-4 and soil Methylomirabilota (Rokubacteria) have been proposed as
#            NOB but not demonstrated. Without the CO2-fixation filter this would be 105.
#     CO2 fixation is NOT required in the default (only 15 of 31 canonical Nitrospira have aclA/aclB; likely MAG
#       incompleteness); reported as a2:co2_fixation (Calvin | aclA/aclB | 3HP/4HB).
#     Nitrospiraceae with no nxr hit (2 non-comammox winners) cannot be called.
########################
a2_putative = FALSE
a2 = tibble::tibble(
  `a2:nxr` = any_of01(add01(c("Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA", "Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB"))),
  `a2:nxrAB` = all_of01(add01(c("Nitrogen_cycling__nxrA__nitrite_oxidoreductase_nxrA", "Nitrogen_cycling__nxrB__nitrite_oxidoreductase_nxrB"))),
  `a2:co2_fixation` = as.integer(calvin | aclab | hp4hb))
a2$`a2:putative_NOB` = as.integer(a2$`a2:nxrAB` == 1 & a2$`a2:co2_fixation` == 1 & guilds$terminal_oxidase == 1 &
                                    guilds$methane_oxidation == 0 & !nitrospira_fam)
guilds = dplyr::bind_cols(guilds, a2) %>%
  dplyr::mutate(A2_nitrite_oxidizers = as.integer(`a2:nxr` == 1 & nitrospira_fam &
                                                    (`a1:comammox` == 0 | comammox_guild == "both")),
                A2_with_putative = as.integer(A2_nitrite_oxidizers == 1 | `a2:putative_NOB` == 1),
                guild_A2_NO2_oxidizers = if (a2_putative) A2_with_putative else A2_nitrite_oxidizers)
hcore_cols = unique(c(hcore_cols, colnames(a2)))
message(sprintf("winners: A2 %d (%s; comammox_guild = %s); Nitrospiraceae canonical %d + comammox with nxr %d; putative NOB %d; previous nitrite_oxidation %d; A2 with CO2 fixation %d; A1 & A2 overlap %d",
                sum(guilds$guild_A2_NO2_oxidizers[wn] == 1), if (a2_putative) "with putative NOB" else "Nitrospiraceae only", comammox_guild,
                sum(guilds$`a2:nxr`[wn] == 1 & nitrospira_fam[wn] & guilds$`a1:comammox`[wn] == 0),
                sum(guilds$`a2:nxr`[wn] == 1 & guilds$`a1:comammox`[wn] == 1),
                sum(guilds$`a2:putative_NOB`[wn] == 1), sum(guilds$nitrite_oxidation[wn] == 1),
                sum(guilds$guild_A2_NO2_oxidizers[wn] == 1 & guilds$`a2:co2_fixation`[wn] == 1), sum(guilds$guild_A1_NH4_oxidizers[wn] == 1 & guilds$guild_A2_NO2_oxidizers[wn] == 1)))

########################
# 4c. A3 methane (CH4) oxidizers
#     ECOSYS autotroph N = 3 (nitro.f L1126-1216): aerobic CH4 oxidizer. CH4 comes from methanogenesis (TCH4H from H5 +
#     TCH4A from A5) plus CH4 dissolving from soil air / atmosphere; Michaelis-Menten on aqueous CH4 (CCK4 = 1.2e-3,
#     high affinity); O2 demand 5.33 g O2 per g C oxidized + 2.67 per g C respired, and N = 3 is on the O2-uptake list,
#     so no activity without O2; cell C comes from CH4 itself (ECHO = 0.75), no CO2 limitation term. ECOSYS has no
#     anaerobic methane oxidizer guild.
#     Gene signature: methane monooxygenase (pmoCAB, or sMMO mmoXYZ) + methanol dehydrogenase (MDH: mxaF | xoxF) +
#     formaldehyde oxidation/assimilation (H4MPT, RuMP, serine or Calvin).
#     Previous call `methane_oxidation` = curated pmo (data/bin2amopmo.txt) & an ETC subunit = 61 winners (the ETC
#       condition removes nothing). By family: Methylomonadaceae 14 (canonical type I methanotrophs; MDH 14, H4MPT 13,
#       RuMP 12), Beijerinckiaceae 4 (Methylocapsa), CALGFH01/HRBIN12/ZC4RG35 (Actinomycetota) 30 with NO MDH, H4MPT or
#       RuMP (likely copper monooxygenases for other substrates, e.g. short alkanes), Binataceae/Bin18 8 (MDH 2;
#       uncertain), 5 single genomes in other families (all with MDH).
#     A methanotroph must oxidize the methanol its monooxygenase makes, so MDH is required:
#       A3 = curated pmo & MDH (mxa "methanol oxidation pathway calcium" | xoxF "... lanthanide")
#                                                                           [DEFAULT, a3_rule = "pmo_mdh"; 24 winners]
#       a3_rule = "pmo":      curated pmo only (previous call; 61)
#       a3_rule = "taxonomy": curated pmo & known methanotroph family (Methylomonadaceae, Methylococcaceae,
#                             Methylocystaceae, Beijerinckiaceae, Methylacidiphilaceae; 18)
#     Not used:
#       - terminal oxidase: 27 of 61 lack a complete-oxidase call (incl. 10 of 14 Methylomonadaceae; MAG incompleteness)
#       - sMMO (mmoX & (mmoY | mmoZ)): 3 winners, none a canonical methanotroph (Methylophilaceae, Rhodocyclaceae);
#         reported as a3:sMMO. The bins2traits column built from mmo genes was mislabelled "anaerobic methane oxidation
#         pathway" and is now "soluble methane monooxygenase (sMMO)" (prepare_analysis_inputs_traits.R).
#       - serine-pathway trait (81% of winners; glyA alone counts), uninformative.
#     Reported, not in A3: a3:ANME = Methanoperedenaceae (anaerobic CH4 oxidation by reverse methanogenesis, mcr; no
#       ECOSYS guild). NC10 Methylomirabilaceae (48 winners) have no pmo hit, so are not called.
########################
a3_rule = "pmo_mdh"
a3 = tibble::tibble(
  `a3:pmo` = as.integer(traits[[paste0(mt, "aerobic methane oxidation pathway")]] == 1),
  `a3:MDH` = as.integer(traits[[paste0(mt, "methanol oxidation pathway calcium")]] == 1 |
                          traits[[paste0(mt, "methanol oxidation pathway lanthanide")]] == 1),
  `a3:sMMO` = as.integer(all_of01(hmm01("mmoX")) == 1 & any_of01(hmm01(c("mmoY", "mmoZ"))) == 1),
  `a3:H4MPT` = as.integer(traits[[paste0(mt, "H4MPT pathway")]] == 1),
  `a3:RuMP` = as.integer(traits[[paste0(mt, "formaldehyde assimilation with RuMP pathway")]] == 1),
  `a3:methanotroph_family` = as.integer(grepl("__(Methylomonadaceae|Methylococcaceae|Methylocystaceae|Beijerinckiaceae|Methylacidiphilaceae)$", family)),
  `a3:ANME` = as.integer(grepl("__Methanoperedenaceae$", family)))
guilds = dplyr::bind_cols(guilds, a3) %>%
  dplyr::mutate(A3_methane_oxidizers = as.integer(`a3:pmo` == 1 & `a3:MDH` == 1),
                A3_pmo_only = `a3:pmo`,
                A3_known_families = as.integer(`a3:pmo` == 1 & `a3:methanotroph_family` == 1),
                guild_A3_CH4_oxidizers = switch(a3_rule, pmo_mdh = A3_methane_oxidizers, pmo = A3_pmo_only, taxonomy = A3_known_families))
hcore_cols = unique(c(hcore_cols, colnames(a3)))
message(sprintf("winners: A3 %d (a3_rule = %s); pmo & MDH %d, pmo only %d, pmo & known family %d; sMMO %d; ANME %d",
                sum(guilds$guild_A3_CH4_oxidizers[wn] == 1), a3_rule, sum(guilds$A3_methane_oxidizers[wn] == 1), sum(guilds$A3_pmo_only[wn] == 1),
                sum(guilds$A3_known_families[wn] == 1), sum(guilds$`a3:sMMO`[wn] == 1), sum(guilds$`a3:ANME`[wn] == 1)))

########################
# 5a. H4 acetogenic fermenters
#     ECOSYS N = 4 (nitro.f, see guild-key notes above): strictly anaerobic (no O2 uptake, O2-inhibited),
#     ferments DOC -> 67% acetate + 33% CO2 + H2 (fixed 0.111 x respired C; H2 is not tied to any enzyme and is
#     consumed only by H2-trophic methanogens). Li et al. 2025 have no fermenter group.
#     Genome rule (HMMs checked against ST2/KEGG):
#       acetylCoA_formation = PFOR: por (K03737) | (porA K00169 & porB K00170)   pyruvate -> acetyl-CoA + CO2
#                           | PFL:  pflD (K00656)                                 pyruvate -> acetyl-CoA + formate
#                             (2-oxoacid:ferredoxin oxidoreductases oforA-D are broader and not used)
#       acetate_formation   = ackA (K00925)                                       acetyl-P -> acetate (bacteria)
#                           | acdA (K01905, ADP-forming acetyl-CoA synthetase)    acetyl-CoA -> acetate (archaea)
#                             acdA is not in the microTrait output (no rule uses it); it is read from the
#                             additional-HMM table (data/additional_hmms/bins2additionaltraits.txt,
#                             Fermentation__acdA__K01905); acdB (K22224) is not available.
#                             pta (K00625/K13788) is not required: only ~14% of ackA genomes have a pta hit.
#       anaerobe            = no complete heme-copper oxidase (tox:heme_copper = 0); bd oxidase allowed
#       not_autotroph       = not ATP-citrate lyase aclA|aclB (K15230/K15231; PFOR runs in reverse in rTCA
#                             autotrophs) and not in the A1, A2 or A3 guilds (section 4; follows their switches)
#     The current `fermentation` guild (any of 8 microTrait fermentation traits) is not used: it is driven by
#     poxB (aerobic pyruvate oxidase) and 43% of its genomes have a heme-copper oxidase.
#     Reported, not required:
#       ferm:H2_evolving   = [FeFe] group A | [NiFe] group 4 hydrogenase (METABOLIC HMMs, additional-HMM table);
#                            consistent with ECOSYS's H2 output but found in only ~3% of winners
#       ferm:alt_products  = bins2traits_final fermentation traits for lactate+ethanol, alcohols, butylene glycol,
#                            acetone; used in the option H4_fermenters_altproducts (acetate | other product)
#     h4_products = "acetate" (DEFAULT) or "any" selects which variant is the `H4` column.
#     h4_require_h2 = TRUE (option; DEFAULT FALSE) additionally requires an H2-evolving hydrogenase
#       (ferm:H2_evolving), matching ECOSYS's H2 output with a genome feature; written as H4_fermenters_H2evolving
#       (acetate products) regardless of the switch. Few winners qualify (~0.8%) because these hydrogenase
#       groups are rare in the MAGs.
########################
h4_products = "acetate"
h4_require_h2 = FALSE
ru = "Resource Use:Chemotrophy:chemoorganoheterotrophy:fermentation of pyruvate to "
alt_traits = paste0(ru, c("lactate and ethanol", "alcohols", "butylene glycol", "acetone"))
stopifnot(all(alt_traits %in% colnames(traits)), identical(traits$id, guilds$id))
ferm = tibble::tibble(
  `ferm:PFOR` = any_of01(cbind(hmm01("por"), all_of01(hmm01(c("porA", "porB"))) == 1)),
  `ferm:PFL` = any_of01(hmm01("pflD")),
  `ferm:ackA` = any_of01(hmm01("ackA")),
  `ferm:acdA` = any_of01(add01("Fermentation__acdA__K01905")),
  `ferm:rTCA_aclAB` = any_of01(hmm01(c("aclA", "aclB"))),
  `ferm:H2_evolving` = any_of01(add01(grep("^Hydrogenases__(fefe-group-a|nife-group-4)", colnames(addhmm), value = TRUE))),
  `ferm:alt_products` = any_of01(as.matrix(traits[alt_traits]) == 1))
ferm$`ferm:acetylCoA_formation` = as.integer(ferm$`ferm:PFOR` == 1 | ferm$`ferm:PFL` == 1)
ferm$`ferm:acetate_formation` = as.integer(ferm$`ferm:ackA` == 1 | ferm$`ferm:acdA` == 1)
guilds = dplyr::bind_cols(guilds, ferm) %>%
  dplyr::mutate(
    `ferm:not_autotroph` = as.integer(`ferm:rTCA_aclAB` == 0 & guild_A1_NH4_oxidizers == 0 & guild_A2_NO2_oxidizers == 0 & guild_A3_CH4_oxidizers == 0),
    H4_acetogenic_fermenters = as.integer(`ferm:acetylCoA_formation` == 1 & `ferm:acetate_formation` == 1 &
                                          `tox:heme_copper` == 0 & `ferm:not_autotroph` == 1),
    H4_fermenters_altproducts = as.integer(`ferm:acetylCoA_formation` == 1 & (`ferm:acetate_formation` == 1 | `ferm:alt_products` == 1) &
                                           `tox:heme_copper` == 0 & `ferm:not_autotroph` == 1),
    H4_fermenters_H2evolving = as.integer(H4_acetogenic_fermenters == 1 & `ferm:H2_evolving` == 1),
    guild_H4_acetogenic_fermenters = if (h4_products == "any") H4_fermenters_altproducts else H4_acetogenic_fermenters,
    guild_H4_acetogenic_fermenters = if (h4_require_h2) as.integer(guild_H4_acetogenic_fermenters == 1 & `ferm:H2_evolving` == 1) else guild_H4_acetogenic_fermenters)
hcore_cols = c(hcore_cols, colnames(ferm), "ferm:acetylCoA_formation", "ferm:acetate_formation", "ferm:not_autotroph")
hcore_cols = unique(hcore_cols)
message(sprintf("winners: H4 %.1f%% (acetate) / %.1f%% (any product) / %.1f%% (acetate + H2-evolving hydrogenase); H4 = %s, require H2 = %s; acdA %.1f%%, acdA-only (no ackA) H4 %.1f%%; H4 with H2-evolving hydrogenase %.1f%%; H4 & H1 %.1f%%",
                pw(guilds$H4_acetogenic_fermenters), pw(guilds$H4_fermenters_altproducts), pw(guilds$H4_fermenters_H2evolving), h4_products, h4_require_h2, pw(guilds$`ferm:acdA`),
                pw(guilds$H4_acetogenic_fermenters == 1 & guilds$`ferm:ackA` == 0),
                pw(guilds$guild_H4_acetogenic_fermenters == 1 & guilds$`ferm:H2_evolving` == 1), pw(guilds$guild_H4_acetogenic_fermenters == 1 & guilds$guild_H1_obligate_aerobes == 1)))

########################
# 5b. H5 acetotrophic (acetoclastic) methanogens
#     ECOSYS N = 5 (nitro.f L849-903, L1394-1401): uses only acetate from the complex's acetate pool (FGOAP = 1;
#     Michaelis-Menten OQKAM, rate VMXM), acetate -> 50% CH4 + 50% CO2; no O2 uptake (ROXYM = 0) and no O2-inhibition
#     term in this branch; energy yield set by acetate concentration (GOMX). Its acetate comes from the H4 fermenters.
#     Li et al. 2025 (= `acetoclastic_methanogenesis` above): 'acetoclastic methanogenesis_key' (cdhC | acsC | acsD)
#       & (mcrA | mcrB | mcrG). Any CODH/ACS subunit is not specific: CODH/ACS is used by all methanogens and ANME
#       for carbon assimilation, and by Wood-Ljungdahl bacteria. In winners it flags 9 genomes: 1 Methanotrichaceae
#       (true acetoclast), 4 Methanoperedenaceae (ANME-2d, anaerobic methane OXIDIZERS by reverse methanogenesis),
#       3 Methanospirillaceae (hydrogenotrophic), 1 Methanomassiliicoccales (methyl-reducing); 8 of the 9 are also
#       called hydrogenotrophic.
#     Genes cannot separate these groups with the available HMMs: the Methanothrix, Methanoperedens and
#     Methanospirillum MAGs share complete mcrABG, mtr, CODH/ACS (cdhABC, acsC), acss and the C1 pathway
#     (fwdA, ftr, mtd, mer); acetate activation does not help (ackA & pta absent in all 10 mcr genomes; acss, AMP-
#     forming acetyl-CoA synthetase, is in 55% of winners incl. bacteria).
#     Acetoclastic methanogenesis is known only from two families of the Methanosarcinales: Methanosarcinaceae
#     (Methanosarcina; acetate kinase + phosphotransacetylase) and Methanotrichaceae (Methanothrix; acetyl-CoA
#     synthetase). So taxonomy (GTDB family) decides acetoclasty, on top of genome evidence for methanogenesis:
#       H5 = mcr complete (mcrA & mcrB & mcrG)                               methyl-CoM -> CH4
#            & CODH/ACS (cdhA | cdhB | cdhC)                                  acetyl-CoA cleavage
#            & methyl transfer to CoM (any tmtrA-H)                           CH3-H4MPT -> CH3-CoM
#            & family in {Methanotrichaceae, Methanosarcinaceae}             [DEFAULT, h5_taxonomy = TRUE]
#       H5_genome_only (option, h5_taxonomy = FALSE): same genome evidence & acetate activation
#            (ackA & (pta1 | pta2) | acss) instead of the family filter; not recommended (picks up ANME and
#            hydrogenotrophs).
#     Reported: meth:ANME flags Methanoperedenaceae (no ECOSYS guild: ECOSYS methanotrophs are aerobic, A3);
#     Methanospirillaceae / Methanoflorentaceae belong to A5 (hydrogenotrophic); Methanomassiliicoccales
#     (methyl-reducing) have no ECOSYS guild.
########################
h5_taxonomy = TRUE
meth = tibble::tibble(
  `meth:mcr_complete` = all_of01(hmm01(c("mcrA", "mcrB", "mcrG"))),
  `meth:CODH_ACS` = any_of01(hmm01(c("cdhA", "cdhB", "cdhC"))),
  `meth:mtr` = any_of01(hmm01(c("tmtrA", "tmtrB", "tmtrC", "tmtrD", "tmtrE", "tmtrF", "tmtrG", "tmtrH"))),
  `meth:acetate_activation` = as.integer((all_of01(hmm01("ackA")) == 1 & any_of01(hmm01(c("pta1", "pta2"))) == 1) | any_of01(hmm01("acss")) == 1),
  `meth:acetoclastic_family` = as.integer(grepl("__(Methanotrichaceae|Methanosarcinaceae)$", family)),
  `meth:ANME` = as.integer(grepl("__Methanoperedenaceae$", family)))
meth$`meth:methanogen_core` = as.integer(meth$`meth:mcr_complete` == 1 & meth$`meth:CODH_ACS` == 1 & meth$`meth:mtr` == 1)
guilds = dplyr::bind_cols(guilds, meth) %>%
  dplyr::mutate(H5_acetotrophic_methanogens = as.integer(`meth:methanogen_core` == 1 & `meth:acetoclastic_family` == 1),
                H5_genome_only = as.integer(`meth:methanogen_core` == 1 & `meth:acetate_activation` == 1),
                guild_H5_acetotrophic_methanogens = if (h5_taxonomy) H5_acetotrophic_methanogens else H5_genome_only)
hcore_cols = unique(c(hcore_cols, colnames(meth)))
message(sprintf("winners: H5 %d genomes (taxonomy) / %d (genome only); H5 = %s; Li et al. acetoclastic %d; mcr complete %d; methanogen core %d; ANME (Methanoperedenaceae) %d",
                sum(guilds$H5_acetotrophic_methanogens[wn] == 1), sum(guilds$H5_genome_only[wn] == 1),
                if (h5_taxonomy) "taxonomy" else "genome only", sum(guilds$acetoclastic_methanogenesis[wn] == 1),
                sum(guilds$`meth:mcr_complete`[wn] == 1), sum(guilds$`meth:methanogen_core`[wn] == 1), sum(guilds$`meth:ANME`[wn] == 1)))

########################
# 5c. H6 aerobic N2 fixers
#     ECOSYS N = 6: an aerobic DOC heterotroph (same O2 block as N = 1-3, nitro.f L698-712; growth efficiency ENFX,
#     EOMN = 75, i.e. lower than H1) that also fixes N2 (L2111-2148): part of growth respiration (RGN2F) is diverted
#     to N2 fixation when biomass N is below its maximum N:C, limited by dissolved N2 (Km ZFKM) and nonstructural C;
#     yield EN2F(6) = EN2X = GO2X/GN2X (0.2 g N per g C respired; 8x the anaerobic N2 fixers, EN2Y, N = 7).
#     So in genome terms: H6 = H1 (aerobic DOC respiration) + nitrogenase.
#     Li et al. 2025 (= `aerobic_diazotroph` above): nitrogen fixation (any of nifD/K/H, anfG, vnfDGKH) & ETC (~97% of
#       winners); 54% of its winner members have no terminal oxidase (e.g. Geobacteraceae, Methanoperedenaceae).
#     Nitrogenase (hmm_matrix; winners): nifH 92, nifD 84, nifK 84, nifHDK 57; vnf/anf 0; nifENB not in the HMM set.
#       nifH-only genomes (24) are mostly lineages that also have complete nifHDK and lower completeness (median
#       CheckM 74% vs 92%), i.e. likely incomplete MAGs, BUT include 5 Methanospirillaceae with nifH only: NifH-like
#       paralogs of methanogens (e.g. CfbC, coenzyme F430 biosynthesis) that the nifH HMM can pick up. Requiring a MoFe
#       subunit removes these while tolerating one missing MoFe subunit (e.g. the only Alphaproteobacterium,
#       Xanthobacteraceae, has nifH & nifD without nifK).
#       H6 = nitrogenase: nifH & (nifD | nifK)                     [DEFAULT, h6_nitrogenase = "partial"; 68 winners]
#            & H1_obligate_aerobes (heterotrophy_core & terminal_oxidase)
#            & not autotroph (ferm:not_autotroph: no aclA/aclB; not in A1, A2 or A3)
#       h6_nitrogenase = "complete" uses nifH & nifD & nifK (57 winners).
#     Caveats: Rhizobiales nif genes often sit on symbiosis islands/plasmids that are rarely binned, so H6 is likely
#     under-called; the strict terminal-oxidase rules miss some aerobes in incomplete MAGs (affects H1/H2/H6 alike).
########################
h6_nitrogenase = "partial"
nfix = tibble::tibble(
  `nfix:nifH` = all_of01(hmm01("nifH")),
  `nfix:nitrogenase_partial` = as.integer(all_of01(hmm01("nifH")) == 1 & any_of01(hmm01(c("nifD", "nifK"))) == 1),
  `nfix:nitrogenase_complete` = all_of01(hmm01(c("nifH", "nifD", "nifK"))))
nfix$`nfix:nitrogenase` = if (h6_nitrogenase == "complete") nfix$`nfix:nitrogenase_complete` else nfix$`nfix:nitrogenase_partial`
guilds = dplyr::bind_cols(guilds, nfix) %>%
  dplyr::mutate(H6_aerobic_N2_fixers = as.integer(`nfix:nitrogenase` == 1 & H1_obligate_aerobes == 1 & `ferm:not_autotroph` == 1),
                guild_H6_aerobic_N2_fixers = H6_aerobic_N2_fixers)
hcore_cols = unique(c(hcore_cols, colnames(nfix)))
message(sprintf("winners: H6 %d genomes (nitrogenase = %s); nitrogenase partial %d / complete %d; nitrogenase & H1 %d; Li et al. aerobic diazotroph %d",
                sum(guilds$guild_H6_aerobic_N2_fixers[wn] == 1), h6_nitrogenase, sum(guilds$`nfix:nitrogenase_partial`[wn] == 1), sum(guilds$`nfix:nitrogenase_complete`[wn] == 1),
                sum(guilds$`nfix:nitrogenase`[wn] == 1 & guilds$H1_obligate_aerobes[wn] == 1), sum(guilds$aerobic_diazotroph[wn] == 1)))

########################
# 5d. H7 anaerobic (acetogenic) N2 fixers
#     ECOSYS N = 7 shares the fermentation code with N = 4 (nitro.f L782-800, L1382-1393): DOC -> 33.3% CO2 +
#     66.7% acetate, + H2 (11.1% of respired C); energy yield depends on H2 and acetate concentrations; only the
#     growth-efficiency term differs from N = 4 (L798-800). N2 fixation uses the same code as H6 (L2127-2137) but
#     yield EN2F(7) = EN2Y = GCHX/GN2X (0.024 g N per g C respired, vs 0.2 for H6).
#     So in genome terms: H7 = H4 + nitrogenase (as H6 = H1 + nitrogenase).
#     Li et al. 2025 (= `anaerobic_diazotroph` above): N fixation & no ETC subunit -> 1 winner (nearly all genomes
#       have some ETC subunit); not usable.
#     Winners: nitrogenase 68 -> & PFOR|PFL 59 -> & ackA|acdA 30 -> & no heme-Cu 19 -> & not autotroph 17 (= H4).
#       Acetate formation removes most candidates: of 26 nitrogenase genomes that are anaerobic (no heme-Cu) and not
#       autotrophs but not H4, 20 have PFOR/PFL and only 4 have ackA/acdA (mostly Nitrospirota UBA9217); they include
#       3 Methanoperedenaceae (ANME), hence the methanogen/ANME exclusion in the option.
#       H7 = nfix:nitrogenase (nifH & (nifD | nifK), see h6_nitrogenase)
#            & H4 (PFOR|PFL & ackA|acdA & no heme-Cu oxidase & not autotroph; follows the h4_* switches)
#                                                                      [DEFAULT, h7_require_acetate = TRUE; 17 winners]
#       H7_no_acetate (option, h7_require_acetate = FALSE): nfix:nitrogenase & acetyl-CoA formation (PFOR|PFL)
#            & no heme-Cu oxidase & not autotroph & not methanogen core & not ANME (tolerates a missed ackA call).
#     Caveats: many members are Fe(III)-reducing Desulfuromonadia (Geobacteraceae, DSM-12255, Pseudopelobacteraceae),
#     i.e. anaerobic respirers; ECOSYS has no iron-reducer guild, so H7 (or H4) is the closest home. Genomes with a bd
#     oxidase only can meet both H6 and H7 (3 winners); see the exclusivity notes in H1.
########################
h7_require_acetate = TRUE
guilds = guilds %>%
  dplyr::mutate(H7_anaerobic_N2_fixers = as.integer(`nfix:nitrogenase` == 1 & guild_H4_acetogenic_fermenters == 1),
                H7_no_acetate = as.integer(`nfix:nitrogenase` == 1 & `ferm:acetylCoA_formation` == 1 & `tox:heme_copper` == 0 &
                                             `ferm:not_autotroph` == 1 & `meth:methanogen_core` == 0 & `meth:ANME` == 0),
                guild_H7_anaerobic_N2_fixers = if (h7_require_acetate) H7_anaerobic_N2_fixers else H7_no_acetate)
message(sprintf("winners: H7 %d genomes (%s); with acetate %d / without acetate requirement %d; H6 & H7 overlap %d; Li et al. anaerobic diazotroph %d",
                sum(guilds$guild_H7_anaerobic_N2_fixers[wn] == 1), if (h7_require_acetate) "acetate required" else "no acetate requirement",
                sum(guilds$H7_anaerobic_N2_fixers[wn] == 1), sum(guilds$H7_no_acetate[wn] == 1),
                sum(guilds$guild_H6_aerobic_N2_fixers[wn] == 1 & guilds$guild_H7_anaerobic_N2_fixers[wn] == 1), sum(guilds$anaerobic_diazotroph[wn] == 1)))

########################
# 5e. Exclusivity between guilds (options; overlap is allowed by default)
#     (a) bd-oxidase exclusivity, oxidase_exclusive = TRUE: H1/H6 (aerobic) need ANY terminal oxidase, bd included,
#         while H4/H7 (fermenters) only forbid a HEME-COPPER oxidase, so every genome in both H1 & H4, or both
#         H6 & H7, has a bd oxidase as its only terminal oxidase. bd oxidase has high O2 affinity and is common in
#         anaerobes and microaerophiles, often scavenging O2 (e.g. protecting nitrogenase) rather than powering aerobic
#         growth. So, by oxidase type: heme-copper -> aerobic guild; bd only + fermentation genes -> fermenter guild:
#           H1_not_bd_fermenter = H1_obligate_aerobes & not H4            (winners: H1 & H4 overlap 79)
#           H6_not_bd_fermenter = H6_aerobic_N2_fixers & not H7           (winners: H6 & H7 overlap 3, all bd only)
#         Caveat: some bd-only genomes are normally aerobes (e.g. Kineosporiaceae, Actinomycetota), so this may send
#         them to the fermenter guild; leaving the overlap lets ECOSYS O2 competition sort it out. H2 & H4 overlap
#         (also bd only) is not touched by this option.
#     (b) h1_exclusive = TRUE (set in 3c): H1 also excludes H2, H6 and H7 (separate ECOSYS populations):
#           H1_obligate_aerobes_exclusive = H1_obligate_aerobes & not H2 & not H6 & not H7
#         (replaces the provisional exclusion of the old `nitrogenfixation` call).
#     Final columns: H1 = H1_obligate_aerobes, minus H4 if (a), minus H2/H6/H7 if (b); H6 = minus H7 if (a).
########################
oxidase_exclusive = FALSE
guilds = guilds %>%
  dplyr::mutate(H1_not_bd_fermenter = as.integer(H1_obligate_aerobes == 1 & guild_H4_acetogenic_fermenters == 0),
                H6_not_bd_fermenter = as.integer(H6_aerobic_N2_fixers == 1 & guild_H7_anaerobic_N2_fixers == 0),
                H1_obligate_aerobes_exclusive = as.integer(H1_obligate_aerobes == 1 & guild_H2_facultative_anaerobes == 0 & guild_H6_aerobic_N2_fixers == 0 & guild_H7_anaerobic_N2_fixers == 0),
                guild_H1_obligate_aerobes = if (oxidase_exclusive) H1_not_bd_fermenter else H1_obligate_aerobes,
                guild_H1_obligate_aerobes = if (h1_exclusive) as.integer(guild_H1_obligate_aerobes == 1 & guild_H2_facultative_anaerobes == 0 & guild_H6_aerobic_N2_fixers == 0 & guild_H7_anaerobic_N2_fixers == 0) else guild_H1_obligate_aerobes,
                guild_H6_aerobic_N2_fixers = if (oxidase_exclusive) H6_not_bd_fermenter else H6_aerobic_N2_fixers)
message(sprintf("winners: H1 %d (default %d; not bd-fermenter %d; exclusive of H2/H6/H7 %d) | H6 %d (default %d; not bd-fermenter %d) | oxidase_exclusive = %s, h1_exclusive = %s; overlaps H1&H4 %d, H6&H7 %d",
                sum(guilds$guild_H1_obligate_aerobes[wn] == 1), sum(guilds$H1_obligate_aerobes[wn] == 1), sum(guilds$H1_not_bd_fermenter[wn] == 1),
                sum(guilds$H1_obligate_aerobes_exclusive[wn] == 1), sum(guilds$guild_H6_aerobic_N2_fixers[wn] == 1), sum(guilds$H6_aerobic_N2_fixers[wn] == 1),
                sum(guilds$H6_not_bd_fermenter[wn] == 1), oxidase_exclusive, h1_exclusive,
                sum(guilds$guild_H1_obligate_aerobes[wn] == 1 & guilds$guild_H4_acetogenic_fermenters[wn] == 1), sum(guilds$guild_H6_aerobic_N2_fixers[wn] == 1 & guilds$guild_H7_anaerobic_N2_fixers[wn] == 1)))

########################
# 5f. A5 hydrogenotrophic (H2-trophic) methanogens
#     ECOSYS autotroph N = 5 (nitro.f L1093-1117, L1403-1409): CO2 + H2 -> CH4. H2 supply = aqueous soil H2 + 0.111 x
#     fermentation respiration (TRH2G, from H4/H7); Michaelis-Menten on H2 (H2KM), scaled by aqueous CO2 (XCO2); all
#     respired C goes to CH4 (RCH4X = RGOMO, RCO2X = 0), so CO2 is consumed; H2 uptake = 0.667 x that (RH2GZ); no O2
#     uptake (ROXYM = 0).
#     Gene signature: mcrABG + mtr + CO2-reduction C1 pathway (fwd/fmd, ftr, mch, mtd, mer) + H2 uptake (Frh, Ech/Eha, Mvh).
#     Previous call `hydrogenotrophic_methanogenesis` = bins2traits trait (any fwd*/ftr/mtdch/hmd & methanogenesis
#       trait) & any mcr subunit = 9 winners: 3 Methanospirillaceae + 1 Methanoflorentaceae (hydrogenotrophic, correct),
#       4 Methanoperedenaceae (ANME, anaerobic CH4 OXIDIZERS) and 1 Methanotrichaceae (acetate-only, H5). It misses 3
#       Methanospirillaceae (55-100% complete) that have mtr and the full C1 pathway but no mcr hit (mcr operon likely
#       lost in assembly/binning).
#     Genes cannot separate the groups: the C1 pathway (fwdA, ftr, mtd, mer) is shared by ANME (run in reverse) and
#       Methanothrix; Ech/Eha-type [NiFe] group 4 hydrogenases are in 5 of 6 Methanospirillaceae but also all 4 ANME;
#       Frh (group 3a) and hmd have no hits. As for H5, taxonomy decides the physiology and genes confirm a methanogen:
#       A5 = methanogen evidence: (mcrA | mcrB | mcrG) | (any tmtrA-H & (fwdA | ftr | mtdch | mer))
#            & family in hydrogenotrophic methanogen families (Methanospirillaceae, Methanoregulaceae,
#              Methanomicrobiaceae, Methanocorpusculaceae, Methanoflorentaceae, Methanocellaceae, Methanobacteriaceae,
#              Methanococcaceae, Methanocaldococcaceae, Methanosarcinaceae)      [DEFAULT, a5_rule = "taxonomy"; 7 winners]
#       a5_rule = "mcr":   complete mcrABG & hydrogenotrophic family (4)
#       a5_rule = "genes": previous trait-based call (9)
#     Methanosarcinaceae (Methanosarcina) can use both acetate and H2/CO2, so it would be in both H5 and A5 (none in the
#       winners now). Excluded: Methanotrichaceae (H5), Methanoperedenaceae (ANME; a3:ANME), Methanomassiliicoccales
#       (reduce methyl compounds with H2, not CO2; reported as a5:methyl_reducing, no ECOSYS guild).
########################
a5_rule = "taxonomy"
a5_families = c("Methanospirillaceae", "Methanoregulaceae", "Methanomicrobiaceae", "Methanocorpusculaceae", "Methanoflorentaceae",
                "Methanocellaceae", "Methanobacteriaceae", "Methanococcaceae", "Methanocaldococcaceae", "Methanosarcinaceae")
a5 = tibble::tibble(
  `a5:methanogen_evidence` = as.integer(any_of01(hmm01(c("mcrA", "mcrB", "mcrG"))) == 1 |
                                          (any_of01(hmm01(paste0("tmtr", LETTERS[1:8])))) == 1 &
                                             any_of01(hmm01(c("fwdA", "ftr", "mtdch", "mer"))) == 1),
  `a5:hydrogenotroph_family` = as.integer(grepl(paste0("__(", paste(a5_families, collapse = "|"), ")$"), family)),
  `a5:H2ase_group4` = any_of01(add01("Hydrogenases__nife-group-4a-g__nife-group-4a-g")),
  `a5:methyl_reducing` = as.integer(grepl("Methanomassiliicoccales", traits$order)))
guilds = dplyr::bind_cols(guilds, a5) %>%
  dplyr::mutate(A5_hydrogenotrophic_methanogens = as.integer(`a5:methanogen_evidence` == 1 & `a5:hydrogenotroph_family` == 1),
                A5_complete_mcr = as.integer(`meth:mcr_complete` == 1 & `a5:hydrogenotroph_family` == 1),
                guild_A5_H2trophic_methanogens = switch(a5_rule, taxonomy = A5_hydrogenotrophic_methanogens, mcr = A5_complete_mcr,
                            genes = hydrogenotrophic_methanogenesis))
hcore_cols = unique(c(hcore_cols, colnames(a5)))
message(sprintf("winners: A5 %d (a5_rule = %s); taxonomy %d, complete mcr %d, previous trait call %d; methyl-reducing %d; A5 & H5 overlap %d",
                sum(guilds$guild_A5_H2trophic_methanogens[wn] == 1), a5_rule, sum(guilds$A5_hydrogenotrophic_methanogens[wn] == 1), sum(guilds$A5_complete_mcr[wn] == 1),
                sum(guilds$hydrogenotrophic_methanogenesis[wn] == 1), sum(guilds$`a5:methyl_reducing`[wn] == 1),
                sum(guilds$guild_A5_H2trophic_methanogens[wn] == 1 & guilds$guild_H5_acetotrophic_methanogens[wn] == 1)))

# component-by-component comparison with Li et al.: % of the 6,216 dRep winners (the evaluation set)
w = guilds$id %in% drep_winners
pct = function(v) sprintf("%.1f", 100 * mean(v[w] == 1))
li_rules = c(EMP = "glycolysis-EMP_full", ED = "glycolysis-ED_full", maltose = "maltose degradation",
             galactose = "galactose degradation", galacturonate = "galacturonate degradation",
             glucuronate = "glucuronate degradation", fucose = "fucose degradation", fructose = "fructose degradation",
             glycerol = "glycerol degradation", resorcinol = "resorcinol degradation",
             trehalose = "trehalose degradation", mannose = "mannose degradation")
core_of = c(EMP = "hcore:EMP", ED = "hcore:ED", maltose = "hcore:maltose", galactose = "hcore:galactose",
            galacturonate = "hcore:galacturonate", glucuronate = "hcore:glucuronate", fucose = "hcore:fucose",
            fructose = "hcore:fructose", glycerol = "hcore:glycerol", resorcinol = "hcore:resorcinol",
            trehalose = NA, mannose = NA)
heterotrophy_comparison = tibble::tibble(
  component = c(names(li_rules), "ANY (heterotroph / heterotrophy_core)"),
  LiEtAl_pct_winners = c(sapply(li_rules, function(x) pct(all_of01(rule01(x)))), pct(guilds$heterotroph)),
  core_pct_winners = c(sapply(names(li_rules), function(x) if (is.na(core_of[[x]])) "moved to weak" else pct(guilds[[core_of[[x]]]])),
                           pct(guilds$heterotrophy_core)))
write.table(heterotrophy_comparison, file.path(out_dir, "heterotrophy_core_vs_LiEtAl.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(heterotrophy_comparison), right = FALSE)
message("heterotrophy_weak: ", pct(guilds$heterotrophy_weak), "; maltose-specific uptake: ", pct(guilds$`hcore:maltose_uptake`),
        "; glucose phosphorylation: ", pct(guilds$`hcore:glucose_phosphorylation`))

# sensitivity of heterotrophy_core to each component (dRep winners only)
#   pct_with      = % of winners with the component
#   pct_unique    = % of winners in the core only because of this component
#   core_without  = core % if the component were removed;  drop = core % - core_without
#   weak rows     = % of winners each weak component would add to the core if it were included
Mw = as.matrix(guilds[w, core_parts]) == 1
core_w = rowSums(Mw) > 0
p1 = function(k) round(100 * k / sum(w), 1)
heterotrophy_sensitivity = dplyr::bind_rows(
  lapply(core_parts, function(cmp) {
    others = rowSums(Mw[, setdiff(core_parts, cmp), drop = FALSE]) > 0
    tibble::tibble(component = sub("^hcore:", "", cmp), set = "core",
                   n_with = sum(Mw[, cmp]), pct_with = p1(sum(Mw[, cmp])),
                   n_unique = sum(Mw[, cmp] & !others), pct_unique = p1(sum(Mw[, cmp] & !others)),
                   core_without_pct = p1(sum(others)), drop_pctpoints = round(p1(sum(core_w)) - p1(sum(others)), 1))
  }) %>% dplyr::bind_rows() %>% dplyr::arrange(dplyr::desc(n_unique)),
  lapply(grep("^hweak:", hcore_cols, value = TRUE), function(cmp) {
    v = guilds[[cmp]][w] == 1
    tibble::tibble(component = sub("^hweak:", "", cmp), set = "weak (not in core)",
                   n_with = sum(v), pct_with = p1(sum(v)), n_unique = sum(v & !core_w), pct_unique = p1(sum(v & !core_w)),
                   core_without_pct = NA_real_, drop_pctpoints = NA_real_)
  }) %>% dplyr::bind_rows())
write.table(heterotrophy_sensitivity, file.path(out_dir, "heterotrophy_core_sensitivity_winners.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
components_per_genome = table(rowSums(Mw)[core_w])
message(sprintf("heterotrophy_core in winners: %d (%.1f%%); core components per core genome: %s",
                sum(core_w), p1(sum(core_w)), paste(names(components_per_genome), components_per_genome, sep = ":", collapse = " ")))
print(as.data.frame(heterotrophy_sensitivity), right = FALSE, row.names = FALSE)

guild_cols = setdiff(colnames(guilds), c("id", hcore_cols))

out = g %>%
  dplyr::select(id, dplyr::all_of(taxonomy_cols)) %>%
  dplyr::left_join(checkm, by = c("id" = "genome")) %>%
  dplyr::mutate(drep_winner = id %in% drep_winners) %>%
  dplyr::left_join(growth, by = "id") %>%
  dplyr::left_join(guilds, by = "id") %>%
  dplyr::left_join(g %>% dplyr::select(id, dplyr::all_of(select_traits), dplyr::all_of(rule_cols), dplyr::all_of(gene_cols)), by = "id") %>%
  dplyr::rename(genome = id)
stopifnot(nrow(out) == 12898, !anyNA(out[c(guild_cols, hcore_cols)]))
# the previous calls of section 3 (ETC, heterotroph, ..., hydrogenotrophic_methanogenesis) are used inside this script
# (comparisons, summary) but are not written to genome2ecosysguilds.tsv
previous_cols = c("ETC", "heterotroph", "fermentation", "denitrification", "ammonia_oxidation", "nitrite_oxidation",
                  "nitrogenfixation", "aerobic_diazotroph", "anaerobic_diazotroph", "methane_oxidation",
                  "acetoclastic_methanogenesis", "hydrogenotrophic_methanogenesis", "noETC", "heterotroph_withETC")
stopifnot(all(previous_cols %in% colnames(out)))
final_cols = c("guild_H1_obligate_aerobes", "guild_H2_facultative_anaerobes", "guild_H4_acetogenic_fermenters", "guild_H5_acetotrophic_methanogens", "guild_H6_aerobic_N2_fixers", "guild_H7_anaerobic_N2_fixers", "guild_A1_NH4_oxidizers", "guild_A2_NO2_oxidizers", "guild_A3_CH4_oxidizers", "guild_A5_H2trophic_methanogens")
# column order in genome2ecosysguilds.tsv: genome information, then the 10 final guilds, then for each guild (H1, H2,
# H4, H5, H6, H7, A1, A2, A3, A5) its alternative definitions and the component calls it is built from, then the
# microTrait traits, rules (rule:) and genes (gene:) carried as evidence
by_prefix = function(p) grep(paste0("^", p), colnames(out), value = TRUE)
guild_blocks = list(
  H1 = c("H1_obligate_aerobes", "H1_not_bd_fermenter", "H1_obligate_aerobes_exclusive", "heterotrophy_core", by_prefix("hcore:"),
         "heterotrophy_weak", by_prefix("hweak:"), "terminal_oxidase", by_prefix("tox:")),
  H2 = c("H2_facultative_anaerobes", "H2_facultative_anaerobes_catalyticNO3", by_prefix("dnf:")),
  H4 = c("H4_acetogenic_fermenters", "H4_fermenters_altproducts", "H4_fermenters_H2evolving", by_prefix("ferm:")),
  H5 = c("H5_acetotrophic_methanogens", "H5_genome_only", by_prefix("meth:")),
  H6 = c("H6_aerobic_N2_fixers", "H6_not_bd_fermenter", by_prefix("nfix:")),
  H7 = c("H7_anaerobic_N2_fixers", "H7_no_acetate"),
  A1 = c("A1_ammonia_oxidizers", "A1_with_taxonomy_rescue", by_prefix("a1:")),
  A2 = c("A2_nitrite_oxidizers", "A2_with_putative", by_prefix("a2:")),
  A3 = c("A3_methane_oxidizers", "A3_pmo_only", "A3_known_families", by_prefix("a3:")),
  A5 = c("A5_hydrogenotrophic_methanogens", "A5_complete_mcr", by_prefix("a5:")))
guild_order = c(final_cols, unlist(guild_blocks, use.names = FALSE))
stopifnot(!anyDuplicated(guild_order), setequal(guild_order, setdiff(c(guild_cols, hcore_cols), previous_cols)))
out = out %>% dplyr::relocate(dplyr::all_of(guild_order), .after = optimumT)
write.table(out %>% dplyr::select(-dplyr::all_of(previous_cols)),
            file.path(out_dir, "genome2ecosysguilds.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

########################
# 6. summary: genomes per guild
#    One row per guild column, with:
#      role   = "final"     the ECOSYS guild column (H1, H2, H4-H7, A1-A3, A5; follows the switches above)
#               "variant"   an alternative definition written for comparison (see each section's switches)
#               "component" an intermediate call used to build the guilds (heterotrophy_core, terminal_oxidase, ...)
#      ecosys_guild = the ECOSYS guild a column belongs to (from the column name), NA for component calls
#    The previous calls of section 3 are not included (as in genome2ecosysguilds.tsv).
#    Counts are given for the 6,216 dRep winners (the evaluation set) and for all 12,898 genomes.
########################
component_cols = c("heterotrophy_core", "heterotrophy_weak", "terminal_oxidase")
stopifnot(all(c(final_cols, previous_cols, component_cols) %in% guild_cols))
summary_cols = setdiff(guild_cols, previous_cols)
role_of = function(x) ifelse(x %in% final_cols, "final", ifelse(x %in% component_cols, "component", "variant"))
guild_of = function(x) { y = sub("^guild_", "", x); m = regmatches(y, regexpr("^[HA][0-9]", y)); out = rep(NA_character_, length(x)); out[grepl("^[HA][0-9]", y)] = m; out }
win_out = out %>% dplyr::filter(drep_winner)
summary_tbl = tibble::tibble(guild = summary_cols, role = role_of(summary_cols), ecosys_guild = guild_of(summary_cols)) %>%
  dplyr::left_join(ecosys_guild_key %>% dplyr::select(guild_id, ecosys_name), by = c("ecosys_guild" = "guild_id")) %>%
  dplyr::mutate(winners_n = sapply(guild, function(x) sum(win_out[[x]])),
                winners_pct = round(100 * winners_n / nrow(win_out), 2),
                all_n = sapply(guild, function(x) sum(out[[x]])),
                all_pct = round(100 * all_n / nrow(out), 2),
                role = factor(role, levels = c("final", "variant", "component"))) %>%
  dplyr::arrange(role, match(ecosys_guild, sub("^guild_([HA][0-9]).*", "\\1", final_cols)), dplyr::desc(guild %in% final_cols), guild) %>%
  dplyr::mutate(role = as.character(role))
write.table(summary_tbl, file.path(out_dir, "ecosysguilds_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")
message(nrow(out), " genomes; ", length(guild_cols), " guild columns (", length(final_cols), " final); ", length(select_traits),
        " traits, ", length(select_rules), " rules, ", length(select_genes), " genes carried for checking")
print(as.data.frame(summary_tbl %>% dplyr::filter(role == "final")), row.names = FALSE)
