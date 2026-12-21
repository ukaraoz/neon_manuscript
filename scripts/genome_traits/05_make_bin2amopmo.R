### Step 5: genome x pmo/amo evidence table for curating AMO/PMO calls, in the layout of the East River
### bin2amopmo.txt (EastRiver/synthesis/scripts/neon_manuscript/data/bin2amopmo.txt).
###   input   additional_hmms.out_file                  step 3 (amoA/B/C, K10944-6, pmoA/B/C hits; v5 KOfam: K28504 amoA,
###                                                     K10944_pmoA, sMMO K16157-9/K16161, other SDIMOs)
###           microtrait.per_genome_dir/<id>.prodigal.faa  proteins, rescored for the best-model calls below
###           additional_hmms.hmm_file                  the models compared (fetched with hmmfetch next to hmmsearch)
###           microtrait.tables_dir/hmm_matrix.txt      step 1 (microtrait pmoA-amoA, pmoB-amoB, pmoC-amoC hits)
###           trait_matrix.taxonomy_files               GTDB lineages
###   output  trait_matrix.out_dir/bin2amopmo.txt
###           trait_matrix.out_dir/amopmo_work/         hmmsearch input/output of the best-model calls
###           trait_matrix.out_dir/pmoA_tree_targets.txt   candidates without a lineage call or flagged "pmoA tree target"
###                                                         (A/B/C = amoX/K1094x/microtrait hit)
### Columns 3-4 (the curated AMO and PMO calls): 0 for non-candidates (pmo-amo_OR = 0, incl. flagged weak candidates);
### for candidates, set by lineage_calls below; candidates no rule covers take the CuMMO tree call (step 7,
### cummo_tree.work_dir/cummo_genome_calls.tsv, if present): AMO / PMO / neither from the deepest subunit placed (A > B > C)
### with aLWR >= cummo_tree.min_alwr at group level, and aLWR >= tree_min_alwr_c when only pmoC is placed; candidates
### the tree leaves unresolved (no confident placement, pXMO only, mixed) get AMO = PMO = 0 with a flag ("CuMMO of
### unknown substrate"). Lineage calls are kept; a confident tree call that disagrees is noted in the flag.
### tree_call, tree_basis, tree_aLWR: the step 7 result for every genome placed (targets and controls).
### HMM columns are 1/0 (any hit). Step 4 reads columns 3-4 when trait_matrix.amopmo_file points here.
### 'flag' (last column): notes for weak candidates (flags vector; their pmo-amo_OR is 0) and lineage calls, NA otherwise.
### *_OR columns = additional-HMM pmoX hit OR microtrait pmoX-amoX hit (as in prepare_analysis_inputs_traits.R).
### KOfam subunit A (information only): K28504 (amoA) and K10944_pmoA hit columns; A_score_* = best full-sequence bit
###   score of each model over the genome's proteins and A_score_call = per protein, the higher-scoring model (AMO for
###   K28504, PMO for K10944_pmoA; "<TC" when the winner is below its KOfam threshold), unique calls joined by ";".
###   Scored without cutoffs (E <= 1e-20) for genomes with any pmo/amo hit, since step 2 keeps only hits above TC.
### sMMO columns (information only): microtrait mmoX/Y/Z/C/D, extra-HMM mmoB and mmoD, KOfam mmoX/Y/Z/C (K16157-9, K16161);
###   sMMO_OR = any of them; sMMO_core = mmoX and (mmoY or mmoZ) from either source (the hydroxylase; a lone mmoC
###   reductase or lone mmoX is not sMMO evidence).
### Other soluble di-iron monooxygenases (SDIMO; information only): KOfam hit columns per enzyme; <enzyme>_OR = any
###   subunit; <enzyme>_core = the two hydroxylase subunits (propane prmA+prmC, phenol dmpN+dmpL, toluene tmoA+tmoE,
###   alkene etnC+etnA; butane has only bmoX). SDIMO_alpha_call = per protein, which large-subunit model scores highest
###   (sMMO mmoX K16157, propane prmA K18223, phenol dmpN K16242, toluene tmoA K15760, alkene etnC K22353, butane bmoX
###   K21317), for genomes with any of them or microtrait mmoX; SDIMO_alpha_score = the best score.
### Usage: Rscript 05_make_bin2amopmo.R <config.yaml>
here = dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lib.R"))
cfg = config_arg(); t = cfg$trait_matrix

amo_call = "Resource Use:Chemotrophy:chemolithoautotrophy:aerobic ammonia oxidation"
pmo_call = "Resource Acquisition:Substrate assimilation:C1 compounds:methanotrophy:methane oxidation pathway"
add_cols = c("Nitrogen_cycling:Ammonia_Oxidation__amoA__amoA", "Nitrogen_cycling:Ammonia_Oxidation__amoB__amoB",
             "Nitrogen_cycling:Ammonia_Oxidation__amoC__amoC", "Nitrogen_cycling:Ammonia_Oxidation__amoA-pmoA__K10944",
             "Nitrogen_cycling:Ammonia_Oxidation__amoB-pmoB__K10945", "Nitrogen_cycling:Ammonia_Oxidation__amoC-pmoC__K10946")
pmo_cols = c("Methane_metabolism__pmoA__pmoA", "Methane_metabolism__pmoB__pmoB", "Methane_metabolism__pmoC__pmoC")
mt_cols = c("pmoA-amoA", "pmoB-amoB", "pmoC-amoC")
# soluble MMO (sMMO): information only, not used for pmo-amo_OR or the calls
smmo_mt_cols = c("mmoX", "mmoY", "mmoZ", "mmoC", "mmoD")                       # microtrait: K16157-9, K16161, K16162
smmo_add_cols = c("Methane_metabolism__mmoB__K16160", "Methane_metabolism__mmoD__K16162")   # extra HMMs
smmo_ko_cols = c(mmoX = "Methane_metabolism__mmoX__K16157", mmoY = "Methane_metabolism__mmoY__K16158",   # v5 KOfam
                 mmoZ = "Methane_metabolism__mmoZ__K16159", mmoC = "Methane_metabolism__mmoC__K16161")
ko_A_cols = c("Nitrogen_cycling:Ammonia_Oxidation__amoA__K28504", "Methane_metabolism__pmoA__K10944_pmoA")   # v5 KOfam
# other SDIMOs (v5 KOfam): enzyme -> gene -> step 3 column; core = the two hydroxylase subunits
h = function(enz, gene, ko) setNames(sprintf("Hydrocarbon_oxidation:%s_monooxygenase__%s__%s", enz, gene, ko), gene)
sdimo = list(propane = h("Propane", c("prmA", "prmC", "prmB", "prmD"), c("K18223", "K18224", "K18225", "K18226")),
             phenol  = h("Phenol", c("dmpK", "dmpL", "dmpM", "dmpN", "dmpO", "dmpP"),
                         c("K16249", "K16243", "K16244", "K16242", "K16245", "K16246")),
             toluene = h("Toluene", paste0("tmo", LETTERS[1:6]), paste0("K1576", 0:5)),
             alkene  = h("Alkene", c("etnC", "etnA", "etnB", "etnD"), c("K22353", "K22354", "K22355", "K22356")),
             butane  = h("Butane", c("bmoX", "bmoB"), c("K21317", "K21321")))
sdimo_core = list(propane = c("prmA", "prmC"), phenol = c("dmpN", "dmpL"), toluene = c("tmoA", "tmoE"), alkene = c("etnC", "etnA"))
# best-model comparisons (model name in the HMM file -> label)
cmp_A = c(K28504 = "AMO", K10944_pmoA = "PMO")
cmp_sdimo = c(K16157 = "sMMO", K18223 = "propane", K16242 = "phenol", K15760 = "toluene", K22353 = "alkene", K21317 = "butane")
min_evalue = 1e-20
tree_min_alwr_c = 0.9   # tree call based on pmoC alone: higher confidence needed (subunit C is the weakest basis)
# weak candidates: noted in the last column ('flag') and NOT counted in pmo-amo_OR (set to 0); the per-subunit
# hit and _OR columns keep the evidence as is
flags = c("3300083098_s34" = "weak candidate, pmo-amo_OR set to 0: single microtrait pmoB-amoB hit, no A/C; MQ 62% complete, 580 scaffolds")
# lineage calls for candidates (pmo-amo_OR = 1): GTDB lineage regex -> AMO and PMO call + flag; pmo-amo_OR is kept.
# Candidates matching no rule keep NA calls.
lineage_calls = tibble::tribble(
  ~pattern,           ~amo, ~pmo, ~note,
  # established ammonia oxidizers and methanotrophs: no review needed
  "o__Nitrososphaerales", 1L, 0L, "AMO: ammonia-oxidizing archaea (Nitrososphaerales)",
  "o__Nitrospirales",   1L,   0L, "AMO: comammox Nitrospira (Daims et al. 2015; van Kessel et al. 2015)",
  "f__Nitrosomonadaceae", 1L, 0L, "AMO: betaproteobacterial ammonia oxidizers (Nitrosomonas, Nitrosospira)",
  "g__Nitrosococcus",   1L,   0L, "AMO: gammaproteobacterial ammonia oxidizer",
  "g__Methylocystis",   0L,   1L, "PMO: Methylocystis, pMMO methanotroph",
  "p__Chloroflexota",   0L,   0L, paste("neither AMO nor PMO: copper membrane monooxygenase (CuMMO) genes, substrate unknown;",
                                        "no Chloroflexota is known to oxidize ammonia or methane; may be a hydrocarbon",
                                        "monooxygenase (HMO, short-chain alkane oxidation) as in other non-proteobacterial",
                                        "CuMMOs (e.g. Actinomycetota Mycobacterium, Nocardioides)"),
  "o__Rokubacteriales", 0L,   0L, paste("neither AMO nor PMO: copper membrane monooxygenase (CuMMO/xmo) genes; Ivanova et al. 2022",
                                        "(Microorganisms 10:11) found no pmo genes in 60 Rokubacteriales MAGs, but xmoCAB in some;",
                                        "their XmoA clusters with actinobacterial short-chain alkane monooxygenases (Nocardioides CF8,",
                                        "Mycolicibacterium NBB3/NBB4), not with methanotroph PmoA (incl. NC10); peat Rokubacteriales",
                                        "did not respond to methane; proposed short-chain alkane oxidizers (substrate unverified)"),
  "o__JACCXJ01",        0L,   1L, paste("PMO: GTDB JACCXJ01 = USCgamma, high-affinity atmospheric methane oxidizers with pmoCAB and",
                                        "no sMMO (Wang et al. 2026, ISME Commun 6:ycag151; Bay et al. 2025, Nat Commun 16:10295);",
                                        "evidence is genomic and pmoA abundance, activity not measured"),
  # no literature for these two; the counts in the notes are from the NEON 6,667 set (Dec 2026)
  "f__SHXO01",          0L,   0L, paste("neither AMO nor PMO: CuMMO in an uncharacterized Burkholderiales family; no literature;",
                                        "substrate unknown; pmoA tree target (Burkholderiales includes ammonia oxidizers)"),
  "f__Stellaceae",      0L,   0L, paste("neither AMO nor PMO: CuMMO in Stellaceae (Rhodospirillales; no known methanotrophs or",
                                        "nitrifiers); only 1 of 77 NEON Stellaceae MAGs carries it: possible horizontal transfer or",
                                        "contamination; substrate unknown; pmoA tree target"))

pick = function(d, cols, what) {
  m = setdiff(cols, colnames(d)); if (length(m)) stop(what, ": columns missing: ", paste(m, collapse = ", "))
  d %>% dplyr::select(id, all_of(unname(cols))) %>% dplyr::mutate(id = as.character(id), across(-id, ~ as.integer(!is.na(.) & . > 0)))
}
sdimo_cols = unname(unlist(sdimo))
add = pick(read_tsv_plain(cfg$additional_hmms$out_file),
           c(add_cols, ko_A_cols, pmo_cols, smmo_add_cols, smmo_ko_cols, sdimo_cols), "additional HMMs")
mt = pick(read_tsv_plain(file.path(cfg$microtrait$tables_dir, "hmm_matrix.txt")), c(mt_cols, smmo_mt_cols), "microtrait hmm_matrix")
tax = read_gtdb_taxonomy(unlist(t$taxonomy_files), id_col = t$taxonomy_id_col %||% "user_genome",
                         classification_col = t$taxonomy_classification_col %||% "classification") %>%
  dplyr::select(id = user_genome, classification)

ids = genome_ids(cfg)
out = tibble(id = ids) %>% dplyr::left_join(tax, by = "id") %>% dplyr::left_join(add, by = "id") %>% dplyr::left_join(mt, by = "id")
miss = c(additional = sum(is.na(out[[add_cols[1]]])), microtrait = sum(is.na(out[[mt_cols[1]]])), taxonomy = sum(is.na(out$classification)))
if (any(miss[1:2] > 0)) stop("genomes missing from step outputs: ", paste(names(miss), miss, collapse = ", "))
out = out %>%
  dplyr::mutate(`pmoA-amoA_OR` = as.integer(Methane_metabolism__pmoA__pmoA == 1 | `pmoA-amoA` == 1),
                `pmoB-amoB_OR` = as.integer(Methane_metabolism__pmoB__pmoB == 1 | `pmoB-amoB` == 1),
                `pmoC-amoC_OR` = as.integer(Methane_metabolism__pmoC__pmoC == 1 | `pmoC-amoC` == 1),
                `pmo-amo_OR` = as.integer(`pmoA-amoA_OR` == 1 | `pmoB-amoB_OR` == 1 | `pmoC-amoC_OR` == 1),
                sMMO_OR = as.integer(if_any(all_of(unname(c(smmo_mt_cols, smmo_add_cols, smmo_ko_cols))), ~ . == 1)),
                # hydroxylase alpha + beta or gamma, microtrait or KOfam
                sMMO_core = as.integer((mmoX == 1 | .data[[smmo_ko_cols[["mmoX"]]]] == 1) &
                                       (mmoY == 1 | mmoZ == 1 | .data[[smmo_ko_cols[["mmoY"]]]] == 1 | .data[[smmo_ko_cols[["mmoZ"]]]] == 1)),
                !!amo_call := NA, !!pmo_call := NA) %>%
  dplyr::select(id, classification, all_of(c(amo_call, pmo_call, add_cols, mt_cols)),
                `pmoA-amoA_OR`, `pmoB-amoB_OR`, `pmoC-amoC_OR`, `pmo-amo_OR`, all_of(pmo_cols), all_of(ko_A_cols),
                all_of(unname(c(smmo_mt_cols, smmo_add_cols, smmo_ko_cols))), sMMO_OR, sMMO_core, all_of(sdimo_cols)) %>%
  dplyr::mutate(flag = unname(flags[id]), `pmo-amo_OR` = ifelse(is.na(flag), `pmo-amo_OR`, 0L))
# non-candidates: no CuMMO evidence counted, so neither AMO nor PMO
out[[amo_call]][out$`pmo-amo_OR` == 0] = 0L; out[[pmo_call]][out$`pmo-amo_OR` == 0] = 0L
for (i in seq_len(nrow(lineage_calls))) {
  r = lineage_calls[i, ]
  hit = out$`pmo-amo_OR` == 1 & !is.na(out$classification) & grepl(r$pattern, out$classification)
  out[[amo_call]][hit] = r$amo; out[[pmo_call]][hit] = r$pmo
  out$flag[hit] = ifelse(is.na(out$flag[hit]), r$note, paste(out$flag[hit], r$note, sep = "; "))
  message(sum(hit), " candidates matching ", r$pattern, ": AMO = ", r$amo, ", PMO = ", r$pmo)
}
# candidates without a lineage call: the step 7 tree targets (fixed before tree calls fill them in)
lineage_uncalled = out$id[out$`pmo-amo_OR` == 1 & is.na(out[[amo_call]])]

# ---- CuMMO tree calls (step 7) ----
tree_dir = cfg$cummo_tree$work_dir
tree_f = file.path(tree_dir, "cummo_genome_calls.tsv"); plc_f = file.path(tree_dir, "cummo_placements.tsv")
out$tree_call = NA_character_; out$tree_basis = NA_character_; out$tree_aLWR = NA_real_
if (file.exists(tree_f) && file.exists(plc_f)) {
  tc = read_tsv_plain(tree_f) %>% dplyr::mutate(genome = as.character(genome))
  pl = read_tsv_plain(plc_f) %>% dplyr::mutate(genome = as.character(genome))
  # confidence of the call: best group-level aLWR among the basis subunit's proteins with that call
  conf = tc %>% dplyr::select(genome, basis, call) %>%
    dplyr::left_join(pl %>% dplyr::select(genome, subunit, pcall = call, group_aLWR), by = "genome") %>%
    dplyr::filter(subunit == basis & pcall == call) %>%
    dplyr::group_by(genome) %>% dplyr::summarise(aLWR = max(as.numeric(group_aLWR)), .groups = "drop")
  tc = tc %>% dplyr::left_join(conf, by = "genome")
  i = match(out$id, tc$genome); k = !is.na(i)
  out$tree_call[k] = tc$call[i[k]]; out$tree_basis[k] = as.character(tc$basis[i[k]]); out$tree_aLWR[k] = tc$aLWR[i[k]]
  usable = !is.na(out$tree_call) & out$tree_call %in% c("AMO", "PMO", "neither") &
    (out$tree_basis != "C" | (!is.na(out$tree_aLWR) & out$tree_aLWR >= tree_min_alwr_c))
  where = function(j) sprintf("subunit %s placement, aLWR %.2f; A: %s; B: %s; C: %s", out$tree_basis[j], out$tree_aLWR[j],
                              tc$A[i[j]], tc$B[i[j]], tc$C[i[j]])
  add_flag = function(j, txt) out$flag[j] <<- ifelse(is.na(out$flag[j]), txt, paste(out$flag[j], txt, sep = "; "))
  # uncalled candidates: tree call, or 0/0 when the tree cannot resolve them
  nac = out$`pmo-amo_OR` == 1 & is.na(out[[amo_call]])
  j = which(nac & usable)
  out[[amo_call]][j] = as.integer(out$tree_call[j] == "AMO"); out[[pmo_call]][j] = as.integer(out$tree_call[j] == "PMO")
  add_flag(j, paste0("tree (step 7): ", out$tree_call[j], " from ", where(j)))
  j2 = which(nac & !usable)
  out[[amo_call]][j2] = 0L; out[[pmo_call]][j2] = 0L
  add_flag(j2, paste0("CuMMO of unknown substrate: tree (step 7) ",
                      ifelse(is.na(out$tree_call[j2]), "not placed", paste0("call '", out$tree_call[j2], "'")),
                      ifelse(is.na(out$tree_call[j2]), "", paste0(" not confident (", where(j2), ")")), "; AMO = PMO = 0"))
  # lineage-called candidates: note a confident disagreement
  lc = out$`pmo-amo_OR` == 1 & !nac & usable
  lin_lab = ifelse(out[[amo_call]] == 1, "AMO", ifelse(out[[pmo_call]] == 1, "PMO", "neither"))
  j3 = which(lc & lin_lab != out$tree_call)
  if (length(j3)) add_flag(j3, paste0("tree (step 7) disagrees: ", out$tree_call[j3], " (", where(j3), ")"))
  message(length(j), " uncalled candidates called from the tree (", paste(names(table(out$tree_call[j])), table(out$tree_call[j]),
          collapse = ", "), "); ", length(j2), " left unresolved (AMO = PMO = 0); ", length(j3),
          " lineage calls the tree disagrees with")
} else message("no step 7 results in ", tree_dir, ": uncalled candidates stay NA")

# SDIMO enzyme summaries
for (e in names(sdimo)) {
  out[[paste0(e, "_OR")]] = as.integer(rowSums(out[, unname(sdimo[[e]]), drop = FALSE] == 1) > 0)
  if (e %in% names(sdimo_core))
    out[[paste0(e, "_core")]] = as.integer(rowSums(out[, unname(sdimo[[e]][sdimo_core[[e]]]), drop = FALSE] == 1) == 2)
}

# ---- best-model calls: rescore proteins with the compared models, no cutoffs ----
a = cfg$additional_hmms; hmmsearch = a$hmmsearch %||% "hmmsearch"
hmmfetch = if (grepl("/", hmmsearch)) file.path(dirname(hmmsearch), "hmmfetch") else "hmmfetch"
work = file.path(t$out_dir, "amopmo_work"); dir.create(work, showWarnings = FALSE, recursive = TRUE)
best_model = function(gids, labels, tag) {   # per protein: the highest-scoring model; per genome: calls + best score
  if (!length(gids)) return(tibble(id = character()))
  f = function(ext) file.path(work, paste0(tag, ext))
  writeLines(names(labels), f(".models"))
  if (system2(hmmfetch, c("-f", a$hmm_file, f(".models")), stdout = f(".hmm"))) stop("hmmfetch failed for ", tag)
  hl = readLines(f(".hmm")); nm = sub("^NAME +", "", hl[grepl("^NAME ", hl)])
  tc = setNames(as.numeric(sapply(strsplit(sub("^TC +", "", hl[grepl("^TC ", hl)]), " +"), `[`, 1)), nm)
  con = file(f(".faa"), "w")
  for (g in gids) {
    x = readLines(file.path(cfg$microtrait$per_genome_dir, paste0(g, ".prodigal.faa")))
    writeLines(sub("^>(\\S+).*", paste0(">", g, "|\\1"), x), con)
  }
  close(con)
  if (system2(hmmsearch, c("--cpu", "8", "-E", min_evalue, "--noali", "--domtblout", f(".domtblout"), f(".hmm"), f(".faa")),
              stdout = FALSE)) stop("hmmsearch failed for ", tag)
  d = readLines(f(".domtblout")); d = d[!startsWith(d, "#")]
  if (!length(d)) return(tibble(id = character()))
  d = do.call(rbind, lapply(strsplit(d, " +"), function(v) data.frame(target = v[1], model = v[4], score = as.numeric(v[8]))))
  d %>% dplyr::distinct(target, model, .keep_all = TRUE) %>%
    dplyr::mutate(id = sub("\\|.*", "", target)) %>%
    dplyr::group_by(id) %>% dplyr::mutate(genome_best = max(score)) %>%
    dplyr::group_by(id, target) %>% dplyr::slice_max(score, n = 1, with_ties = FALSE) %>%
    dplyr::mutate(call = paste0(labels[model], ifelse(score < tc[model], "(<TC)", ""))) %>%
    dplyr::group_by(id) %>%
    dplyr::summarise(call = paste(sort(unique(call)), collapse = ";"), best = max(genome_best), .groups = "drop")
}
model_scores = function(tag) {   # best score per genome and model, from the domtblout written by best_model
  d = readLines(file.path(work, paste0(tag, ".domtblout"))); d = d[!startsWith(d, "#")]
  if (!length(d)) return(tibble(id = character()))
  do.call(rbind, lapply(strsplit(d, " +"), function(v) data.frame(id = sub("\\|.*", "", v[1]), model = v[4], score = as.numeric(v[8])))) %>%
    dplyr::group_by(id, model) %>% dplyr::summarise(score = max(score), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = model, values_from = score, names_prefix = "A_score_")
}
# subunit A: genomes with any pmo/amo evidence (candidates, flagged, or a KOfam A hit)
ids_A = out$id[out$`pmo-amo_OR` == 1 | !is.na(out$flag) | rowSums(out[, ko_A_cols] == 1) > 0]
A = best_model(ids_A, cmp_A, "subunitA")
if (nrow(A)) A = A %>% dplyr::select(id, A_score_call = call) %>% dplyr::left_join(model_scores("subunitA"), by = "id")
for (m in names(cmp_A)) if (!paste0("A_score_", m) %in% colnames(A)) A[[paste0("A_score_", m)]] = numeric(nrow(A))
out = out %>% dplyr::left_join(A %>% dplyr::select(id, all_of(paste0("A_score_", names(cmp_A))), A_score_call), by = "id")
# SDIMO large subunit: genomes with any large-subunit hit (KOfam) or microtrait mmoX
alpha_cols = c(smmo_ko_cols[["mmoX"]], sdimo$propane[["prmA"]], sdimo$phenol[["dmpN"]], sdimo$toluene[["tmoA"]],
               sdimo$alkene[["etnC"]], sdimo$butane[["bmoX"]])
ids_S = out$id[out$mmoX == 1 | rowSums(out[, unname(alpha_cols)] == 1) > 0]
S = best_model(ids_S, cmp_sdimo, "sdimo_alpha")
out = out %>% dplyr::left_join(S %>% dplyr::select(id, SDIMO_alpha_call = call, SDIMO_alpha_score = best), by = "id")
message(length(ids_A), " genomes rescored for subunit A (K28504 vs K10944_pmoA); ", length(ids_S),
        " for the SDIMO large subunit")
out = out %>% dplyr::relocate(flag, .after = dplyr::last_col())
if (miss["taxonomy"]) message(miss["taxonomy"], " genomes without a GTDB lineage (classification NA)")
message(sum(out$`pmo-amo_OR`), " genomes with pmo-amo_OR = 1 (candidates for AMO/PMO calls); ",
        sum(out$id %in% names(flags)), " flagged weak candidates with pmo-amo_OR = 0")
message(sum(is.na(out[[amo_call]])), " candidates without an AMO/PMO call (NA)")
write_tsv_plain(out, file.path(t$out_dir, "bin2amopmo.txt"))

# pmoA tree targets: candidates without a lineage call, or whose flag asks for the tree
tree = out %>%
  dplyr::filter(`pmo-amo_OR` == 1 & (id %in% lineage_uncalled | grepl("pmoA tree target", flag))) %>%
  dplyr::transmute(id, classification,
                   A = paste(.data[[add_cols[1]]], .data[[add_cols[4]]], `pmoA-amoA`, sep = "/"),
                   B = paste(.data[[add_cols[2]]], .data[[add_cols[5]]], `pmoB-amoB`, sep = "/"),
                   C = paste(.data[[add_cols[3]]], .data[[add_cols[6]]], `pmoC-amoC`, sep = "/"),
                   called = ifelse(id %in% lineage_uncalled, "no", "yes")) %>%
  dplyr::arrange(classification, id)
write_tsv_plain(tree, file.path(t$out_dir, "pmoA_tree_targets.txt"))
