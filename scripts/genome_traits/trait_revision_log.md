# Trait revision log

Signed-off changes to the trait definitions and hierarchy of `genome_traits_final.tsv`, in the order made. Each
entry: what changed, why, the numbers, and where it is implemented. Rule-level detail is in the dated comments of
`trait_rules.R`; open items are in `trait_hierarchy_review.md`.

Earlier fixes (before this log, all 2026-12-17/18): rTCA (773 -> 8 MAGs), reductive acetyl-CoA (74 -> 34), serine
pathway (5,386 -> 88), sulfate (1,383 -> 18) and sulfite (49 -> 33) as electron acceptors.

## 2026-12-18: urea hydrolysis (content)

- "Resource Acquisition:Substrate degradation:Ammonia scavenging from urea" renamed **"urea hydrolysis (urease)"**.
- Old rule: any urease subunit from the additional HMMs (1,735 MAGs). It duplicated microtrait's Stress pH "urease
  system" (any subunit, microtrait HMMs; 1,828 MAGs; r = 0.96), and included single small-subunit hits.
- New rule: ureC (catalytic alpha) + at least one of ureA, ureB, ureAB, from either HMM source: **1,557 MAGs** (189
  dropped, 11 added). Moved from the step 3 to the step 4 rule list (needs microtrait HMMs).
- "urease system" under Stress Tolerance pH kept unchanged (user decision).
- Files: `trait_rules.R`, `reference/microtrait_final_columns.txt`. Traits: 209 (unchanged).

## 2026-12-18: CO oxidation (content)

- Two new traits under `Resource Use:Chemotrophy:chemolithoautotrophy:`, next to H2 oxidation:
  - **"CO oxidation:aerobic (form I CoxL)"**: >= 1 CoxL hit with the form I active-site motif AYxCSFR:
    **1,416 MAGs** (Actinomycetota 783, Pseudomonadota 256, Acidobacteriota 105, Chloroflexota 93).
  - **"CO oxidation:anaerobic (Ni-CODH)"**: Ni-CODH (cooS or archaeal cdhA) without acetyl-CoA synthase (acsB,
    cdhC): **26 MAGs**. Weak call (may be CO detoxification, or an incomplete reductive acetyl-CoA pathway).
- Why the motif: the coxL models (K03520, coxL_v2) also hit form II CoxL-like proteins (not CO dehydrogenases) and
  other molybdopterin enzymes: 11,488 hits, 1,609 form I, 3,513 form II, 6,366 neither; any K03520 hit = 2,886 MAGs.
  No HMM-coverage filter for this step: the 80% filter lost 166 form-I MAGs, half with full-length proteins.
- Removed the unused step 3 draft "Resource Use:aerobic CO oxidation" (any K03520 hit; never in the final matrix).
- New step `03b_coxl_forms.R` (config section `coxl_forms:`) -> `results/genome_traits/coxl_forms/`; step 4 joins
  `coxl_form1`. Files: `03b_coxl_forms.R`, `04_build_trait_matrix.R`, `trait_rules.R`, config,
  `reference/microtrait_final_columns.txt`, README. Traits: 209 -> **211**.

## 2026-12-18: Calvin cycle (content, item 2a)

- "…:CO2 fixation:Calvin Cycle" now needs prk AND a RuBisCO large subunit (rbcL, form I or form II model).
- Old rule: any one of prk, rbcS, rbcL, form I, form II: 836 MAGs. New: **449 MAGs**.
- Dropped: RuBisCO without prk (177; includes archaeal form III, salvage not Calvin, and 27 rbcS-only), prk alone
  (186; large kinase family). Some are likely true Calvin organisms missing a gene in an incomplete MAG (median
  completeness 67-71% vs 73%).
- Done ahead of the derived chemolitho auto/hetero traits, which use CO2 fixation. Files: `trait_rules.R`. Traits: 211.

## 2026-12-18: thiosulfate oxidation (content, item 2b)

- "…:chemolithoautotrophy:thiosulfate oxidation" now needs the Sox core SoxB + SoxY + SoxZ (SoxYZ separate or fused
  model). Old rule: any one of soxA, soxB, soxX, soxYZ, doxA, doxD, tsdA: 1,713 MAGs. New: **265 MAGs**
  (Alphaproteobacteria 199, Gammaproteobacteria 46, Methylomirabilota 18).
- doxD dropped (doxA has 0 hits; lone doxD in 908 MAGs is likely the unrelated DoxD-like family). SoxAX and SoxCD not
  required (SoxAX models weak; Sox without SoxCD still oxidizes thiosulfate).
- New trait **"thiosulfate oxidation to tetrathionate (TsdA)"**: tsdA, **386 MAGs** (user decision: separate trait).
- Files: `trait_rules.R`, `reference/microtrait_final_columns.txt`. Traits: 211 -> **212**.

## 2026-12-18: sulfite and iron oxidation (content, checked before item 2c)

- **Sulfite oxidation**: SoeABC complete OR SorA + SorB (was sorA OR sorB OR SoeABC). 513 -> **147 MAGs** (all SoeABC).
  366 MAGs had sorB alone (small cytochrome c subunit only). The microtrait sorA model hits no NEON MAG (SorA likely
  assigned to the related soxC model).
- **Iron oxidation**: Cyc2 cluster 1 OR PioA OR FoxE OR FoxA + FoxB (was any single Fox/Cyc2-cluster-1/sulfocyanin/
  PioA subunit). 203 -> **2 MAGs** (191 had FoxZ alone). The 2 remaining calls are FoxA + FoxB in Nitrososphaeria
  (genus CADDZS01), themselves doubtful (FoxA is heme-copper oxidase-like). Cyc2 cluster 2 (134 MAGs) not used and
  not added as a trait (user decision).
- Files: `trait_rules.R`. Traits: 212.

## 2026-12-18: derived chemolithoautotrophy / chemolithoheterotrophy (content, item 2c)

- Two new derived traits under `Resource Use:Chemotrophy:chemolithotrophy:` (the branch name planned in hierarchy
  item 3): **chemolithoautotrophy** = >= 1 growth-relevant donor AND >= 1 CO2 fixation pathway: **218 MAGs**
  (Pseudomonadota 115, Thermoproteota 71); **chemolithoheterotrophy** = donor, no fixation pathway: **565 MAGs**
  (Pseudomonadota 341, Acidobacteriota 86, Methylomirabilota 26).
- Donors (`LITHO_GROWTH_DONORS` in `trait_rules.R`): ammonia, nitrite, sulfide, sulfur, sulfite, thiosulfate (Sox),
  iron, arsenite oxidation; H2 aerobic low affinity and anaerobic respiratory; anaerobic CO (Ni-CODH). Excluded
  (user decision, set B): atmospheric H2 (1h), aerobic CO (form I CoxL), TsdA.
- Fixation (`CO2_FIX_PATHWAYS`): Calvin, 3HP/4HB, reductive acetyl-CoA, rTCA (not carboxysome).
- Inputs fixed first (items 2a, 2b, sulfite, iron above). Known caveat: nitrite oxidation (26 MAGs, 23 without
  fixation) may include NarGH nitrate reductases; not re-checked.
- Tier 2 trace-gas traits (microbial CO production, methylphosphonate CH4, nosZ clades) skipped (user decision).
- Files: `trait_rules.R`, `reference/microtrait_final_columns.txt`. Traits: 212 -> **214**.

## 2026-12-18: trace-gas traits (content, Tier 1 items 1-6)

- **Atmospheric CH4 oxidation** `…methanotrophy:aerobic methane oxidation:atmospheric (USCalpha/USCgamma pMMO)`:
  curated PMO whose PmoA/B/C place in USCalpha/USCgamma on the step 7 tree: **12 MAGs** (of 15 PMO). Step 4 joins
  `pmo_usc` from `cummo_tree/cummo_genome_calls.tsv`.
- **N2O sink / source classes** under denitrification: "N2O reduction without N2O production (nosZ, no nor)" **72**;
  "N2O production without N2O reduction (nor, no nosZ)" **311**.
- New top-level branch **`Trace gas cycling:`** with per-gas roll-ups: H2 consumption **1,123** (1h, low affinity,
  anaerobic respiratory, hydrogenotrophic methanogenesis), H2 production **180** ([FeFe] A1/A3, group 4, nitrogenase;
  group 3 in neither), CO consumption **1,442**, CH4 consumption **15**, CH4 production **17**, N2O consumption **93**,
  N2O production **332**; plus "atmospheric trace-gas scavenging" **1,997** (1h | form I CoxL | USC pMMO) and
  "trace-gas oxidation with CO2 fixation" **259** ((1h | form I CoxL) & fixation pathway).
- No CO production trait (Tier 2 skipped). Explainer page: artifact "Trace-gas trait inference".
- Files: `trait_rules.R`, `04_build_trait_matrix.R`, `reference/microtrait_final_columns.txt`. Traits: 214 -> **226**.

## 2026-12-18: hierarchy item 1, anaerobic respiration (labels only)

- New mechanism: `reference/trait_renames.tsv` (old_name -> new_name, item, date), applied by step 4 (section 3b)
  after the rules; config `trait_matrix.renames_file`. Rules keep internal names; values verified identical.
- 16 traits moved to one acceptor-based branch `Resource Use:Chemotrophy:anaerobic respiration:`:
  `N:denitrification:<step>` (6, incl. the two N2O classes), `N:DNRA` (from chemoorganoheterotrophy),
  `S:<acceptor>` (6), `Fe:ferric iron`, `As:arsenate`, `Se:selenate`. The misnomer branch
  `chemolithoheterotrophy:anaerobic respiration` now holds only methanogenesis (item 2).
- Traits: 226 (unchanged).

## 2026-12-18: hierarchy item 2, methanogenesis (labels only)

- 7 traits to `Resource Use:Chemotrophy:methanogenesis:`: `hydrogenotrophic (H2/CO2)`, `acetoclastic`,
  `methylotrophic:<methanol|monomethylamine|dimethylamine|trimethylamine|methanethiol>`. The old
  `chemolithoheterotrophy:anaerobic respiration` branch is now empty. Values verified identical. Traits: 226.

## 2026-12-18: hierarchy item 3, chemolithotrophy (labels only)

- Branch `chemolithoautotrophy` renamed `chemolithotrophy` (rules detect donor oxidation only); 14 donor traits
  grouped by donor: `N:` (ammonia oxidation (aerobic), nitrite oxidation), `S:` (sulfide, sulfur, sulfite,
  thiosulfate (Sox), thiosulfate to tetrathionate (TsdA)), `Fe:iron oxidation`, `As:arsenite oxidation`,
  `H2:` (atmospheric high affinity, aerobic low affinity, anaerobic respiratory), `CO:` (aerobic form I CoxL,
  anaerobic Ni-CODH). Derived auto/hetero traits sit in the same branch. Values verified identical. Traits: 226.

## 2026-12-18: hierarchy item 4, methylotrophy (labels; one removal)

- `C1 compounds:methanotrophy:` split into `methanotrophy:` (aerobic methane oxidation (pMMO) 15; atmospheric
  methane oxidation (USCalpha/USCgamma pMMO) 12) and `methylotrophy:` (methanol oxidation: calcium-dependent (MxaF),
  lanthanide-dependent (XoxF); formaldehyde oxidation: direct (FdhA), glutathione-dependent, mycothiol-dependent,
  H4MPT-linked (Fae), H4MPT pathway; H4F pathway; formate oxidation; formaldehyde assimilation: serine cycle, RuMP
  pathway). 13 relabels, values verified identical.
- **Removed** "PHB cycle" (phbC | phaZ, 2,385 MAGs) from the final matrix (user decision): same genes as the
  storage traits (overlap 2,342; r = 0.94 with PHA/PHB biosynthesis). Still in the full matrix.
- Methane oxidation is not duplicated under Resource Use (covered by `Trace gas cycling:CH4:consumption`).
- Traits: 226 -> **225**.

## 2026-12-18: calcium-dependent methanol oxidation (content)

- "…methylotrophy:methanol oxidation:calcium-dependent (MxaF)" now needs MxaF (mxaF_v2, K14028 or microtrait mxaF).
  Old rule: any of mxaF or 8 accessory mxa genes: 792 MAGs, 789 without MxaF (mostly mxaD or mxaJ alone). New:
  **3 MAGs**. Files: `trait_rules.R`. Traits: 225.

## 2026-12-18: hierarchy item 5, misplaced traits (labels only)

- Perchlorate reduction -> `Resource Use:Chemotrophy:anaerobic respiration:Cl:perchlorate`; Chlorite reduction ->
  `…:Cl:chlorite dismutation (Cld)`.
- "Arsenite reduction for detoxification" (arsC) -> `Stress Tolerance:Specific:metalloid stress:arsenate reduction
  for detoxification (ArsC)` (new branch; ArsC reduces arsenate).
- Lon protease -> `Stress Tolerance:General:protection, repair, degradation of denatured/misfolded proteins:Lon
  protease` (sibling of ATP-dependent proteases, which it overlaps).
- lipases, esterases -> `Resource Acquisition:Substrate degradation:lipid degradation:`; fatty acid and aromatics
  degradation -> `…:simple compound degradation:fatty acid degradation` / `…:aromatic compound degradation`.
- Mn(II) oxidation -> `Resource Acquisition:Substrate transformation:metals:Mn(II) oxidation` (new branch).
- 9 relabels, values verified identical. Traits: 225.

## 2026-12-18: hierarchy item 6, central carbon metabolism and ETC (labels only)

- New `Resource Use:Central carbon metabolism:`: glycolysis:EMP pathway, glycolysis:ED pathway (from Acquisition),
  oxidative / nonoxidative pentose phosphate pathway, TCA cycle, glyoxylate cycle (from aerobic respiration).
- New `Resource Use:Chemotrophy:electron transport chain:complex I|II|III`.
- Complex IV -> `Resource Use:Chemotrophy:aerobic respiration:terminal oxidase (complex IV)`, the one O2-specific
  marker; `chemoorganoheterotrophy:` now holds fermentation and H2 evolution/cycling only.
- 10 relabels, values verified identical. Traits: 225.

## 2026-12-18: hierarchy item 7, smaller issues (labels only)

- a. Non-nesting parents: `Substrate uptake:lipid transport` -> `…:lipid transport:other lipid transport`;
  `…:oligosaccharide transport` -> `…:oligosaccharide transport:other oligosaccharide transport`.
- b. `…simple compound degradation:protein degradation` -> `Substrate degradation:protein depolymerization`.
- c. Hydrocarbon traits by process: `hydrocarbon oxidation:propane|toluene|phenol/toluene|alkene|butane (<enzyme>)`.
- d. N sources to `Resource Acquisition:Substrate assimilation:N compounds:organic N mineralization:`: urea
  hydrolysis (urease), cyanate hydrolysis (cyanase), nitrile hydration to amides (nitrile hydratase), nitrile
  hydrolysis to ammonia (nitrilase), formamide hydrolysis (formamidase), methylamine oxidation (methylamine
  dehydrogenase).
- e. `halogenated compound degradation`; `chemoorganoheterotrophy:fermentation:pyruvate to <product>` (5).
- f. `Amino acid utilization:<family>` -> `Resource Use:Amino acid metabolism:aminotransferases:<family>` (8).
- Not changed: osmolyte transport (Acquisition) and transport of compatible solutes (Stress) overlap only partly
  (r = 0.53); both kept, read together.
- 28 relabels, values verified identical. Traits: 225. All 97 relabels are in `reference/trait_renames.tsv`.

## 2026-12-18: nitrite oxidation, interim (content)

- Now needs both nxrA and nxrB (METABOLIC models); was either. 26 -> **14 MAGs**. Of the old 26, only 5 were
  Nitrospiraceae (2 likely comammox) and 2 Nitrospirales NS-4; the rest were Binatia (9), Acidobacteriota
  Angelobacter (3) and others, likely other DMSO-reductase-family enzymes. 9 of 14 Nitrospiraceae MAGs have no nxr call.
- Chemolithoheterotrophy 565 -> 553 (derived trait). Interim: to be replaced by an NxrA reference-tree step.

## 2026-12-18: nitrite oxidation, NxrA reference tree (content; replaces the interim rule)

- New steps 14-15 (`14_build_nxr_refs.sh`, `15_nxr_tree.sh`, `nxr.py`; references `reference/nxr_refs/nxr_refs.tsv`:
  36 UniProt proteins: Nitrospira incl. comammox, Nitrospina, Nitrotoga, Nitrobacter, Nitrococcus, Nitrolancea NXR;
  anammox NXR; NarG; other type II DMSO reductases; NapA/DmsA outgroup). 201 NEON proteins (nxrA or narG models) placed
  with EPA-ng; 170 are NarG.
- Rule: a protein placed in an NXR group, aLWR >= 0.7, or >= 0.5 for Nitrospira-type NXR (user decision: admits
  Nitrospirales NS-4, 0.55). 14 (interim) -> **7 MAGs**: Nitrospiraceae 3 (Nitrospira_C; Palsa-1315 x2, comammox
  candidates), NS-4 1, and 3 outside Nitrospirales to treat with caution: Acidobacteriota 20CM-2-55-15 (Nitrospira-type,
  possibly a contaminating contig), Gammaproteobacteria Steroidobacteraceae and Methylomirabilota CSP1-6 (Nitrobacter-type).
- The Binatia, Angelobacter, Rhodomicrobium and CSP1-6 AR5 hits of the old rule fall near Nitrotoga NXR at aLWR
  0.37-0.42 (unresolved): likely an unrepresented branch of the family. 11 of 14 Nitrospiraceae MAGs have no placeable
  NxrA/NarG protein (fragmented or missing).
- Derived: chemolithoautotrophy 218 -> 217, chemolithoheterotrophy 553 -> 549. Traits: 225.

## 2026-12-18: H2 production, group 4 [NiFe] reference tree + maturation genes (content)

- "energy-converting H2 evolution" (under chemoorganoheterotrophy), and with it "Trace gas cycling:H2:production",
  no longer count any hit to the nife-group-4a-g HMM. A MAG now needs a group 4 large subunit **placed in 4a-4e** on a
  group 4 reference tree, **and the HypA-F maturation genes**: >= 4 of 6, or fewer when the MAG is < 70% complete and
  another MAG of its GTDB family with a placement in the same subgroup has >= 4 (the gap taken as MAG incompleteness).
- Why: the HMM was the only H2 production evidence for 81 of 180 MAGs (39 Terriglobia, 7 Nitrososphaeria).
  - Tree (141 references incl. complex I NuoD/FpoD and MbxL, rooted on complex I + Mbx): none of the 139 NEON proteins
    place with complex I or Mbx, so they are not NuoD. 51 place in 4d, 27 in 4f, 24 in 4b, 27 in 4e, 2 in 4a.
  - 4f excluded: none of the NEON 4f proteins, and none of the 23 Greening 4f references, have the C-terminal [NiFe]
    motif (D[PA]CxxCxx[HR]) that all 4a-4e references keep; 4f has no characterised function.
  - Maturation: Nitrososphaeria (UBA183, CADDZS01; 7 MAGs up to 94% complete) have only HypA and HypE, no HypB, C, D,
    F, in every member: they cannot mature a [NiFe] site. A 93%-complete Verrucomicrobiae MAG has none.
  - Lineage rescue: 3 *Occallatibacter* (53-61% complete) lack the set while 9 of 11 family members with 4d have it.
- Numbers: energy-converting H2 evolution 116 -> **77** MAGs (93 placed in 4a-4e; 72 with >= 4 HypA-F; 5 rescued).
  H2 production 180 -> **149** (lost: 9 Terriglobia, 7 Nitrososphaeria, 3 Verrucomicrobiae, 2 Limnocylindria,
  2 Nitrospiria, 1 each of Anaerolineae, Chloroflexia, Dehalococcoidia, Dormibacteria, Ktedonobacteria,
  Methylomirabilia, Koll11, Bathyarchaeia). No other trait changed.
- Alternative kept for reference (`hyd4_tree.h2_rule: hyp4`): >= 4 HypA-F, no lineage rescue: 72 MAGs, H2 production
  **145**. (`tree`: placement only.)
- Caveats: one 85%-complete Dehalococcoidia MAG with a 4e placement and HypA, B, F is excluded by the 70% cut-off,
  though 4e (Ech) is known in this class. 4d is the weakest subgroup in validation, but 4a-4e are treated alike.
  Several group 4 complexes can also run in reverse (H2 uptake).
- Files: `hyd.py`, `08_build_hyd_refs.sh`, `08b_validate_hyd_refs.sh`, `09_hyd_tree.sh` (config section from
  `HYD_SECTION`, UniProt references, configurable root), new `09b_hyd_maturation.sh`, `reference/hyd4_refs/`,
  `config/neon_drep6667.yaml` (`hyd4_tree:`), `04_build_trait_matrix.R` (section 1g), `trait_rules.R`.

## 2026-12-18: CO production (content; Tier 2 HMMs, v6)

- New trait **"Trace gas cycling:CO:production (heme degradation)"**: a CO-releasing heme oxygenase, KOfam K00510
  (HO-1/HmuO), K21480 (PbsA1) or K07215 (HemO/PigA): **48 MAGs** (Alphaproteobacteria 11, Actinomycetes 10,
  Gammaproteobacteria 8, Terriglobia 6, Bacteroidia 6, Polyangia 4).
- Not counted: K07226 HugZ/HutZ (1,077 MAGs; broad FMN-binding split-barrel family, heme oxygenase activity shown for
  few members), and the non-CO heme oxygenases K07145 IsdG and K21481 MhuD (competitor models; no NEON protein is hit
  by both a CO-releasing and a non-CO model). K00510 has no NEON hits.
- 53 MAGs had a hit before the step 3 coverage filter (alignment >= 80% of the HMM); 48 pass it.
- Caveats in the rule comment: CO is a by-product of iron scavenging (small flux), soil CO is mostly abiotic,
  Ni-acireductone dioxygenase not covered.
- HMM set: step 2 now uses v6 (v5 + 13 Tier 2 KOfam; `all_additional_hmms_v6.hmm`, run 2026-12-18 on all 6,667 MAGs).
  Step 3 output: 591 existing columns identical, 13 new HMM columns. Final matrix: no existing trait changed.
- Files: `config/neon_drep6667.yaml` (v6), `reference/additional_hmms_info.tsv` (rows 582-594), `trait_rules.R`,
  `reference/microtrait_final_columns.txt`. Traits: +1.

## 2026-12-18: phosphonate degradation and CH4 from methylphosphonate (content; Tier 2 HMMs, v6)

- Two new traits from the same genes (KOfam v6, Tier 2): C-P lyase core phnG + phnH + phnI + phnJ, and >= 2 of phnK,
  phnL, phnM (phnM alone also hits other amidohydrolases):
  - **"Resource Acquisition:Substrate assimilation:P compounds:phosphonate degradation (C-P bond cleavage)"**:
    **279 MAGs** (Alphaproteobacteria 209, Gammaproteobacteria 29, Terriglobia 12, Bacteroidia 10,
    Methylomirabilia 9, Actinomycetes 4). Phosphonates as a P source under phosphate limitation.
  - **"Trace gas cycling:CH4:production (methylphosphonate degradation)"**: same 279 MAGs; C-P lyase releases CH4
    when the substrate is methylphosphonate (aerobic, substrate-dependent CH4 source).
- "Trace gas cycling:CH4:production" (methanogenesis, 15 MAGs) unchanged and separate: merging would swamp the
  methanogen signal with aerobic P scavengers.
- 287 MAGs met the gene rule before the step 3 coverage filter (>= 80% of the HMM); 279 pass it. All 7 subunits:
  268 before the filter (alternative not used: it penalises MAGs missing a subunit through incompleteness).
- Methylphosphonate synthase (MPnS, K18049; the substrate's source) is not in the HMM sets (noted for future work).
- Files: `trait_rules.R` (CP_LYASE, PCOMP), `reference/microtrait_final_columns.txt`. No existing trait changed.
  Traits: +2.

## 2026-12-18: ANME, reverse methanogenesis (content)

- MAGs in ANME lineages (`trait_matrix.anme_taxa`, GTDB: Methanoperedenaceae ANME-2d, Methanocomedenaceae ANME-2a/b,
  Methanogasteraceae ANME-2c, Methanophagales ANME-1) with mcr get no methanogenesis (the mcr-based MG column, and so
  all methanogenesis subtraits, are 0) and the new trait **"Resource Acquisition:Substrate assimilation:C1
  compounds:methanotrophy:anaerobic methane oxidation (reverse methanogenesis)"**, which counts in CH4 consumption.
- Why: ANME carry the methanogenesis genes but oxidise CH4 anaerobically (nitrate, Fe(III), Mn(IV)); genes alone
  cannot tell the direction. One NEON MAG: nmdc_wfmag-11-4c4cbp63.1_SemiBin_9 (*Methanoperedens*, 63.5% complete).
- Numbers: CH4 production 17 -> **16**, CH4 consumption 15 -> **16**, hydrogenotrophic methanogenesis 17 -> 16,
  acetoclastic 11 -> 10, H2 consumption 1,123 -> 1,122 (its only route was methanogenesis), anaerobic methane
  oxidation **1**. Its N fixation (and so H2 production) and Fe(III) respiration are unchanged.
- Caveat: taxonomy-based (GTDB). An mcrA tree (ANME mcrA clades) is the gene-based upgrade if more ANME appear.
- Files: `trait_rules.R`, `04_build_trait_matrix.R` (anme column), `config/neon_drep6667.yaml` (anme_taxa),
  `reference/microtrait_final_columns.txt`. Traits: +1.

## Open / future

- Methylphosphonate synthase (MPnS, K18049): needs our own cutoff; see `reference/additional_hmms_notes.md`.
