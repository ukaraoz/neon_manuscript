# ECOSYS guild columns

Definitions of the columns in `genome2ecosysguilds.tsv` that decide the ECOSYS guilds (columns 18–120; the columns of
`drep_winners_guild_heatmap.png`). Counts are for the 6,216 dereplicated genomes; a column counts a genome when its
value is ≥ 1 (the two `dnf:nsteps_*` columns are step counts 0–4).

Role: **final** = the ECOSYS guild column; **default** = the definition the final column uses with the default switches;
**option** = an alternative definition or the input to one, selected by the switch named; **component** = a call the
guilds are built from; **reported** = shown for context, not used by any guild. Some components serve more than one
guild (H6 uses H1's heterotrophy core and terminal oxidase; H7 uses H4; the not-autotroph test uses A1–A3); they are
listed once, under the guild where they first appear.

## Final guilds

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `guild_H1_obligate_aerobes` | final | H1, as set by the switches (default = `H1_obligate_aerobes`) | 1,414 | 22.7 |
| `guild_H2_facultative_anaerobes` | final | H2 (default = `H2_facultative_anaerobes`) | 379 | 6.1 |
| `guild_H4_acetogenic_fermenters` | final | H4 (default = `H4_acetogenic_fermenters`) | 404 | 6.5 |
| `guild_H5_acetotrophic_methanogens` | final | H5 (default = `H5_acetotrophic_methanogens`) | 1 | 0.0 |
| `guild_H6_aerobic_N2_fixers` | final | H6 (default = `H6_aerobic_N2_fixers`) | 13 | 0.2 |
| `guild_H7_anaerobic_N2_fixers` | final | H7 (default = `H7_anaerobic_N2_fixers`) | 17 | 0.3 |
| `guild_A1_NH4_oxidizers` | final | A1 (default = `A1_ammonia_oxidizers`) | 260 | 4.2 |
| `guild_A2_NO2_oxidizers` | final | A2 (default = `A2_nitrite_oxidizers`) | 31 | 0.5 |
| `guild_A3_CH4_oxidizers` | final | A3 (default = `A3_methane_oxidizers`) | 24 | 0.4 |
| `guild_A5_H2trophic_methanogens` | final | A5 (default = `A5_hydrogenotrophic_methanogens`) | 7 | 0.1 |

## H1 obligate aerobes

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H1_obligate_aerobes` | default | `heterotrophy_core` & `terminal_oxidase` | 1,414 | 22.7 |
| `H1_not_bd_fermenter` | option `oxidase_exclusive` | `H1_obligate_aerobes` & not H4 (genomes whose only oxidase is *bd* and that ferment go to H4) | 1,329 | 21.4 |
| `H1_obligate_aerobes_exclusive` | option `h1_exclusive` | `H1_obligate_aerobes` & not H2 & not H6 & not H7 | 1,031 | 16.6 |
| `heterotrophy_core` | component | any of the 10 `hcore:` pathways below (EMP, ED, maltose, galactose, galacturonate, glucuronate, fucose, fructose, glycerol, resorcinol); not `glucose_phosphorylation` or `maltose_uptake` | 2,121 | 34.1 |
| `hcore:glucose_phosphorylation` | reported | glucokinase ∣ glucose PTS (microTrait rules `glucose->G6P`, `glc-1_full`); not required by EMP/ED | 3,911 | 62.9 |
| `hcore:EMP` | component | complete EMP glycolysis from G6P: all 9 microTrait steps G6P→F6P→F16BP→(aldolase) DHAP+G3P, DHAP↔G3P (tpi), G3P→…→pyruvate | 719 | 11.6 |
| `hcore:ED` | component | complete Entner–Doudoroff: G6P→6PGL→6PG→KDPG→pyruvate+G3P | 139 | 2.2 |
| `hcore:maltose_uptake` | reported | maltose-specific uptake: `malEFG` ∣ `thuEFG` ∣ `ganOPQ` ∣ `malEIIB`&`malEIIC` ∣ `malY` | 684 | 11.0 |
| `hcore:maltose` | component | `hcore:maltose_uptake` & (`malQ` ∣ `jgt`) | 404 | 6.5 |
| `hcore:galactose` | component | microTrait rule `galactose degradation` | 482 | 7.8 |
| `hcore:galacturonate` | component | microTrait rule `galacturonate degradation` | 112 | 1.8 |
| `hcore:glucuronate` | component | microTrait rule `glucuronate degradation` | 34 | 0.5 |
| `hcore:fucose` | component | microTrait rule `fucose degradation` | 3 | 0.0 |
| `hcore:fructose` | component | `scrK` (fructokinase) ∣ (`fruK` & fructose PTS `fru1EIIB` ∣ `fru1EIIC`) | 1,046 | 16.8 |
| `hcore:glycerol` | component | microTrait rule `glycerol degradation` | 48 | 0.8 |
| `hcore:resorcinol` | component | microTrait rule `resorcinol degradation` | 21 | 0.3 |
| `heterotrophy_weak` | reported | any of the 3 `hweak:` markers; not used by any guild | 4,060 | 65.3 |
| `hweak:maltose_LiEtAl` | reported | Li et al. maltose rule: `malQ` ∣ `jgt` without maltose uptake | 3,336 | 53.7 |
| `hweak:trehalose` | reported | microTrait `trehalose degradation` (`treS1`, also biosynthetic) | 2,023 | 32.5 |
| `hweak:mannose` | reported | microTrait `mannose degradation` (`manA`, also biosynthetic) | 1,398 | 22.5 |
| `terminal_oxidase` | component | `tox:heme_copper` ∣ `tox:bd` | 3,279 | 52.8 |
| `tox:heme_copper` | component | complete heme-copper oxidase: `cyoABC` (*bo₃*) ∣ `coxABC` (*aa₃*) ∣ `qoxABC` (*aa₃*-600) ∣ `ccoNOP` (*cbb₃*) | 2,007 | 32.3 |
| `tox:bd` | component | *bd* oxidase: `cydA` & `cydB` | 2,210 | 35.6 |

## H2 facultative anaerobes

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H2_facultative_anaerobes` | default | `heterotrophy_core` & `terminal_oxidase` & `dnf:nsteps_complete` ≥ 1 | 379 | 6.1 |
| `H2_facultative_anaerobes_catalyticNO3` | option `h2_nitrate` | as default, but with `dnf:nsteps_catalytic` ≥ 1 | 417 | 6.7 |
| `dnf:NO3_NO2_complete` | component | NO₃⁻→NO₂⁻, complete: (`narG`&`narH`&`narI_dsrM`) ∣ (`napA`&`napB`) | 290 | 4.7 |
| `dnf:NO3_NO2_catalytic` | component (option) | NO₃⁻→NO₂⁻, catalytic subunit only: `narG` ∣ `napA` | 533 | 8.6 |
| `dnf:NO2_NO` | component | NO₂⁻→NO: `nirS` ∣ `nirK` | 773 | 12.4 |
| `dnf:NO_N2O` | component | NO→N₂O: `norB` ∣ `norC` ∣ `norV` ∣ `norW` | 417 | 6.7 |
| `dnf:N2O_N2` | component | N₂O→N₂: `nosZ` | 308 | 5.0 |
| `dnf:nsteps_complete` | component | number of steps present (0–4), NO₃⁻ step = complete version; counted here as ≥ 1 | 1,555 | 25.0 |
| `dnf:nsteps_catalytic` | component (option) | number of steps present (0–4), NO₃⁻ step = catalytic version; counted here as ≥ 1 | 1,719 | 27.7 |

## H4 acetogenic fermenters

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H4_acetogenic_fermenters` | default | `ferm:acetylCoA_formation` & `ferm:acetate_formation` & no `tox:heme_copper` & `ferm:not_autotroph` | 404 | 6.5 |
| `H4_fermenters_altproducts` | option `h4_products` | as default, but acetate ∣ `ferm:alt_products` | 429 | 6.9 |
| `H4_fermenters_H2evolving` | option `h4_require_h2` | `H4_acetogenic_fermenters` & `ferm:H2_evolving` | 55 | 0.9 |
| `ferm:PFOR` | component | pyruvate:ferredoxin oxidoreductase: `por` ∣ (`porA` & `porB`) | 1,549 | 24.9 |
| `ferm:PFL` | component | pyruvate formate-lyase: `pflD` | 237 | 3.8 |
| `ferm:ackA` | component | acetate kinase `ackA` | 2,009 | 32.3 |
| `ferm:acdA` | component | ADP-forming acetyl-CoA synthetase `acdA` (additional-HMM table) | 6 | 0.1 |
| `ferm:rTCA_aclAB` | component | ATP-citrate lyase `aclA` ∣ `aclB` (rTCA autotrophy marker) | 98 | 1.6 |
| `ferm:H2_evolving` | reported / option | [FeFe] group A ∣ [NiFe] group 4 hydrogenase (METABOLIC HMMs) | 192 | 3.1 |
| `ferm:alt_products` | option | microTrait fermentation to lactate/ethanol, alcohols, butylene glycol or acetone | 344 | 5.5 |
| `ferm:acetylCoA_formation` | component | `ferm:PFOR` ∣ `ferm:PFL` | 1,652 | 26.6 |
| `ferm:acetate_formation` | component | `ferm:ackA` ∣ `ferm:acdA` | 2,015 | 32.4 |
| `ferm:not_autotroph` | component | no `ferm:rTCA_aclAB` & not in A1, A2 or A3 | 5,856 | 94.2 |

## H5 acetotrophic methanogens

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H5_acetotrophic_methanogens` | default | `meth:methanogen_core` & `meth:acetoclastic_family` | 1 | 0.0 |
| `H5_genome_only` | option `h5_taxonomy` | `meth:methanogen_core` & `meth:acetate_activation` | 6 | 0.1 |
| `meth:mcr_complete` | component | `mcrA` & `mcrB` & `mcrG` | 10 | 0.2 |
| `meth:CODH_ACS` | component | CODH/ACS: `cdhA` ∣ `cdhB` ∣ `cdhC` | 29 | 0.5 |
| `meth:mtr` | component | any `tmtrA`–`tmtrH` (methyl-H4MPT:CoM methyltransferase) | 199 | 3.2 |
| `meth:acetate_activation` | option | (`ackA` & `pta1` ∣ `pta2`) ∣ `acss` | 3,519 | 56.6 |
| `meth:acetoclastic_family` | component | GTDB family Methanotrichaceae ∣ Methanosarcinaceae | 1 | 0.0 |
| `meth:ANME` | reported | GTDB family Methanoperedenaceae (ANME-2d, anaerobic CH₄ oxidizers; no ECOSYS guild) | 4 | 0.1 |
| `meth:methanogen_core` | component | `meth:mcr_complete` & `meth:CODH_ACS` & `meth:mtr` | 7 | 0.1 |

## H6 aerobic N₂ fixers

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H6_aerobic_N2_fixers` | default | `nfix:nitrogenase` & `H1_obligate_aerobes` & `ferm:not_autotroph` | 13 | 0.2 |
| `H6_not_bd_fermenter` | option `oxidase_exclusive` | `H6_aerobic_N2_fixers` & not H7 | 10 | 0.2 |
| `nfix:nifH` | component | `nifH` | 92 | 1.5 |
| `nfix:nitrogenase_partial` | component | `nifH` & (`nifD` ∣ `nifK`) | 68 | 1.1 |
| `nfix:nitrogenase_complete` | option | `nifH` & `nifD` & `nifK` | 57 | 0.9 |
| `nfix:nitrogenase` | component | the nitrogenase used by H6/H7 (`h6_nitrogenase`; default = partial) | 68 | 1.1 |

## H7 anaerobic N₂ fixers

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `H7_anaerobic_N2_fixers` | default | `nfix:nitrogenase` & H4 | 17 | 0.3 |
| `H7_no_acetate` | option `h7_require_acetate` | `nfix:nitrogenase` & `ferm:acetylCoA_formation` & no `tox:heme_copper` & `ferm:not_autotroph` & not `meth:methanogen_core` & not `meth:ANME` | 35 | 0.6 |

## A1 NH₄⁺ oxidizers

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `A1_ammonia_oxidizers` | default | `a1:amo_curated` | 260 | 4.2 |
| `A1_with_taxonomy_rescue` | option `a1_taxonomy_rescue` | `a1:amo_curated` ∣ `a1:rescued` | 284 | 4.6 |
| `a1:amo_curated` | component | curated ammonia monooxygenase call (`data/bin2amopmo.txt`, amo not pmo) | 260 | 4.2 |
| `a1:AOA` | reported | `a1:amo_curated` & family Nitrososphaeraceae ∣ Nitrosopumilaceae | 197 | 3.2 |
| `a1:AOB` | reported | `a1:amo_curated` & family Nitrosomonadaceae ∣ Nitrosococcaceae | 0 | 0.0 |
| `a1:comammox` | component | `a1:amo_curated` & family Nitrospiraceae (used to keep comammox out of A2) | 63 | 1.0 |
| `a1:rescued` | option | no amo call but family Nitrososphaeraceae, Nitrosopumilaceae, Nitrosomonadaceae or Nitrosococcaceae | 24 | 0.4 |
| `a1:nirK` | reported | `nirK` (nitrifier-denitrification potential) | 685 | 11.0 |
| `a1:co2_fixation` | reported | lineage-appropriate CO₂ fixation: AOA → 3HP/4HB; Nitrospiraceae → `aclA`∣`aclB`; others → Calvin ∣ 3HP/4HB ∣ `aclA`∣`aclB` | 1,035 | 16.7 |

## A2 NO₂⁻ oxidizers

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `A2_nitrite_oxidizers` | default | `a2:nxr` & family Nitrospiraceae & not `a1:comammox` (comammox included if `comammox_guild` = "both") | 31 | 0.5 |
| `A2_with_putative` | option `a2_putative` | `A2_nitrite_oxidizers` ∣ `a2:putative_NOB` | 58 | 0.9 |
| `a2:nxr` | component | `nxrA` ∣ `nxrB` (METABOLIC HMMs) | 372 | 6.0 |
| `a2:nxrAB` | component | `nxrA` & `nxrB` | 259 | 4.2 |
| `a2:co2_fixation` | component | Calvin cycle ∣ `aclA`∣`aclB` ∣ 3HP/4HB | 1,035 | 16.7 |
| `a2:putative_NOB` | option | `a2:nxrAB` & `a2:co2_fixation` & `terminal_oxidase` & not methane oxidizer (pmo-based) & not Nitrospiraceae | 27 | 0.4 |

## A3 CH₄ oxidizers

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `A3_methane_oxidizers` | default | `a3:pmo` & `a3:MDH` | 24 | 0.4 |
| `A3_pmo_only` | option `a3_rule` | `a3:pmo` | 61 | 1.0 |
| `A3_known_families` | option `a3_rule` | `a3:pmo` & `a3:methanotroph_family` | 18 | 0.3 |
| `a3:pmo` | component | curated particulate methane monooxygenase call (`data/bin2amopmo.txt`, pmo not amo) | 61 | 1.0 |
| `a3:MDH` | component | methanol dehydrogenase: Ca-type `mxa` ∣ lanthanide-type `xoxF` | 825 | 13.3 |
| `a3:sMMO` | reported | soluble MMO: `mmoX` & (`mmoY` ∣ `mmoZ`) | 3 | 0.0 |
| `a3:H4MPT` | reported | microTrait `H4MPT pathway` (formaldehyde oxidation) | 400 | 6.4 |
| `a3:RuMP` | reported | microTrait formaldehyde assimilation via RuMP | 84 | 1.4 |
| `a3:methanotroph_family` | option | family Methylomonadaceae ∣ Methylococcaceae ∣ Methylocystaceae ∣ Beijerinckiaceae ∣ Methylacidiphilaceae | 28 | 0.5 |
| `a3:ANME` | reported | family Methanoperedenaceae (anaerobic CH₄ oxidation; not in A3) | 4 | 0.1 |

## A5 H₂-trophic methanogens

| Column | Role | Definition | Genomes | % |
|---|---|---|---|---|
| `A5_hydrogenotrophic_methanogens` | default | `a5:methanogen_evidence` & `a5:hydrogenotroph_family` | 7 | 0.1 |
| `A5_complete_mcr` | option `a5_rule` | `meth:mcr_complete` & `a5:hydrogenotroph_family` | 4 | 0.1 |
| `a5:methanogen_evidence` | component | (`mcrA` ∣ `mcrB` ∣ `mcrG`) ∣ (any `tmtrA`–`H` & (`fwdA` ∣ `ftr` ∣ `mtdch` ∣ `mer`)) | 24 | 0.4 |
| `a5:hydrogenotroph_family` | component | family Methanospirillaceae, Methanoregulaceae, Methanomicrobiaceae, Methanocorpusculaceae, Methanoflorentaceae, Methanocellaceae, Methanobacteriaceae, Methanococcaceae, Methanocaldococcaceae or Methanosarcinaceae | 7 | 0.1 |
| `a5:H2ase_group4` | reported | [NiFe] group 4 hydrogenase (Ech/Eha; METABOLIC) | 172 | 2.8 |
| `a5:methyl_reducing` | reported | order Methanomassiliicoccales (H₂-dependent methyl reduction; no ECOSYS guild) | 1 | 0.0 |
