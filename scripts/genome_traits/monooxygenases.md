# Monooxygenases distinguished by the pmo/amo curation (steps 5-7)

Two unrelated enzyme families. Within each, the HMMs detect the whole family; only the CuMMO tree (step 7) or an
operon rule (sMMO, step 5) separates the members.

- **CuMMO** (copper membrane monooxygenases): detected by 12 HMMs (extra-HMM amoA/B/C, pmoA/B/C, K10944-6;
  microtrait pmoA-amoA, pmoB-amoB, pmoC-amoC; `reference/cummo_refs/cummo_models.tsv`), resolved by placement on
  the reference trees (`reference/cummo_refs/refs.tsv`). Group -> call mapping is in `cummo.py` (`CALL`).
- **SDIMO** (soluble di-iron monooxygenases): detected by microtrait mmoX/Y/Z/C/D and extra-HMM mmoB/mmoD; only a
  complete hydroxylase counts (`sMMO_core` = mmoX and (mmoY or mmoZ), in `bin2amopmo.txt`). No tree.

KEGG KO numbers checked against KEGG (rest.kegg.jp), 2026-12-02.

| Enzyme family | Enzyme / clade (tree label) | Genes | KEGG KO | Substrate | Reference organisms | Group -> call |
|---|---|---|---|---|---|---|
| CuMMO | pMMO, type I (`gamma_typeI`) | pmoCAB | K10944 (pmoA), K10945, K10946 | methane | *Methylococcus capsulatus* Bath, *Methylomonas methanica*, *Methylobacter tundripaludum*, *Methylotuvimicrobium alcaliphilum* 20Z, *Methylosarcina fibrata*, *Methylocaldum szegediense* | PMO -> PMO = 1 |
| CuMMO | pMMO, type II incl. high-affinity pmoA2 (`alpha_typeII`) | pmoCAB | K10944, K10945, K10946 | methane | *Methylosinus trichosporium* OB3b, *Methylocystis* SC2, *M. parvus* | PMO -> PMO = 1 |
| CuMMO | pMMO, *Methylocapsa* (`alpha_Methylocapsa`) | pmoCAB | K10944, K10945, K10946 | methane | *Methylocapsa acidiphila* B2, *M. aurea* KYG | PMO -> PMO = 1 |
| CuMMO | pMMO, USCalpha (`USCalpha`) | pmoCAB | K10944, K10945, K10946 | atmospheric methane | *Methylocapsa* sp. D3K7 | PMO -> PMO = 1 |
| CuMMO | pMMO, USCgamma (`USCgamma`) | pmoCAB | K10944, K10945, K10946 | atmospheric methane | 5 GTDB JACCXJ01 genomes | PMO -> PMO = 1 |
| CuMMO | pMMO, Verrucomicrobia (`verrucomicrobia`) | pmoCAB (3 operons) | K10944, K10945, K10946 | methane | *Methylacidiphilum infernorum* V4, *M. fumariolicum* SolV | PMO -> PMO = 1 |
| CuMMO | pMMO, NC10 (`NC10`) | pmoCAB | K10944, K10945, K10946 | methane | *Ca.* Methylomirabilis limnetica, *M. oxygeniifera* | PMO -> PMO = 1 |
| CuMMO | pMMO, TUSC | pmoCAB | K10944, K10945, K10946 | methane (putative) | no reference | (would be PMO) |
| CuMMO | pXMO | pxmABC | none specific | unknown | extra copies in *Methylomonas*, *Methylocystis* | inside PMO genomes -> PMO = 1 |
| CuMMO | AMO, betaproteobacterial (`beta_AOB`) | amoCAB | K28504 (amoA), K10945, K10946 | ammonia | *Nitrosomonas europaea*, *Nitrosospira multiformis* | AMO -> AMO = 1 |
| CuMMO | AMO, gammaproteobacterial (`gamma_AOB`) | amoCAB | K28504, K10945, K10946 | ammonia | *Nitrosococcus oceani*, *Ca.* Nitrosoglobus terrae | AMO -> AMO = 1 |
| CuMMO | AMO, comammox clade A (`comammox`) | amoCAB | K28504, K10945, K10946 | ammonia | *Ca.* Nitrospira inopinata, *Ca.* N. nitrosa | AMO -> AMO = 1 |
| CuMMO | AMO, comammox clade B (`comammox_cladeB`) | amoCAB | K28504, K10945, K10946 | ammonia | no isolate; 3 soil MAGs of GTDB g__Palsa-1315 (GCA_963801725.1, GCA_035275205.1, GCA_036380815.1), identified by amoA | AMO -> AMO = 1 |
| CuMMO | AMO, archaeal (`archaea_AOA`, root) | amoABC(X) | K28504 (amoA), K10945, K10946 (same KOs as bacterial AMO) | ammonia | *Nitrosopumilus maritimus* SCM1, *Nitrososphaera viennensis* EN76, *Nitrosotalea devaniterrae* | OUTGROUP -> AMO = 1 |
| CuMMO | HMO (`actino_hmo`) | hmoCAB | none specific | C2-C4 alkanes | *Mycolicibacterium chubuense* NBB4, *M. rhodesiae* NBB3 | HMO -> neither |
| CuMMO | BMO, copper type (`actino_bmo`) | bmoCAB | none specific | C2-C4 alkanes, not methane | *Nocardioides* sp. CF8 | HMO -> neither |
| CuMMO | SAR324 CuMMO (`SAR324`) | - | none specific | presumed short alkanes | 2 GTDB SAR324 genomes (B/C only) | HMO -> neither |
| CuMMO | alkane xmo, proteobacterial (`proteo_alkane_xmo`) | xmoCABD | none specific | ethane, propane | *Solimonas aquatica* | HMO -> neither |
| CuMMO | Rokubacteria xmo (`rokubacteria_xmo`) | xmoCAB | none specific | unknown (short alkanes proposed) | Rokubacteria AR15 | OTHER -> neither |
| CuMMO | *Hydrogenophaga* xmo (`proteo_xmo_unknown`) | xmo | none specific | unknown | *Hydrogenophaga* sp. T4 | UNKNOWN -> unresolved |
| CuMMO | *Haliea* ethylene monooxygenase (`haliea_ethylene`) | emoCAB | none specific | ethylene (inferred from growth) | *Haliea* sp. ETY-M (LC064121.1) and ETY-NAG (AB691747.1): operon records, no genomes | UNKNOWN -> unresolved |
| CuMMO | Thermoplasmata CuMMO (`thermoplasmata_angelarchaeales`) | amo/pmo-like ABC | none specific | unknown; ammonia possible | GTDB o__RBG-16-68-12 (*Ca.* Angelarchaeales), up to 8 | UNKNOWN -> unresolved |
| CuMMO | Binatota CuMMO (`binatota`) | - | none specific | mixed: mostly BMO-type, a few TUSC-type | GTDB Binatales (10), Bin18 (4) | CONTEXT -> unresolved |
| CuMMO | NEON uncharacterized (placed, not references) | - | - | tested by the tree | CALGFH01, UBA4738, BP-133, Binatia, *Methylocella*, SHXO01, Stellaceae, Chloroflexota | decided by placement |
| SDIMO | sMMO, soluble methane monooxygenase | mmoXYZBCD | K16157 (X), K16158 (Y), K16159 (Z), K16160 (B), K16161 (C), K16162 (D) | methane (and others) | none (no tree); e.g. *Methylococcus* Bath, *Methylosinus* OB3b, *Methylocella* | `sMMO_core` rule; none in NEON |
| SDIMO | propane monooxygenase | prmABCD | K18223 (prmA), K18224 (prmC), K18225 (prmB), K18226 (prmD) | propane | none (no HMM) | likely source of the 8 lone-mmoX hits |
| SDIMO | butane monooxygenase, soluble type | bmoXYZBCD | K21317-K21322 | butane | none (no HMM); e.g. *Thauera butanivorans* | not detected; possible mmoX cross-hit |
| SDIMO | toluene monooxygenase | tmoABCDEF | K15760-K15765 | toluene | none (no HMM) | not detected; possible mmoX cross-hit |
| SDIMO | phenol/toluene 2-monooxygenase | dmpKLMNOP (pox, tom) | K16249 (dmpK), K16243 (dmpL), K16244 (dmpM), K16242 (dmpN), K16245 (dmpO), K16246 (dmpP) | phenol, toluene | none (no HMM) | not detected; possible mmoX cross-hit |
| SDIMO | alkene monooxygenase | etnABCD; amoABCDEF (alkene) | K22353-K22356 (etn), K22357-K22362 (alkene amo) | alkenes | none (no HMM) | not detected; possible mmoX cross-hit |

## Notes

- **Amplicon set** (`reference/cummo_refs/refs_amplicons.tsv`, built by step 6 as `cummo_amplicons_*`): 36 partial
  pmoA sequences (146-191 aa, subunit A only) of 15 uncultivated soil clusters without genomes (USCalpha RA14/JR1/MHP,
  Cluster 4, USCgamma, JR2, JR3, LL_F11, TXS, LS_mat, TUSC, Cluster 1, RA21, MR1, M84-P22; Knief 2015, Front Microbiol
  6:1346). Kept separate from the full-length reference trees.

- **KEGG now separates pmoA from amoA**: K10944 = pmoA (methane monooxygenase subunit A), K28504 = amoA (ammonia
  monooxygenase subunit A). The extra-HMM `K10944` model predates the split (named "amoA-pmoA" in
  `reference/additional_hmms_info.tsv`) and hits archaeal and bacterial amoA too. Subunits B and C are still shared
  (K10945, K10946).
- KEGG uses the same AMO KOs for archaea and bacteria: *Nitrosopumilus maritimus* SCM1 Nmar_1500/1503/1502 and
  *Nitrososphaera viennensis* EN76 NVIE_027270 (amoA), NVIE_028430 (amoB) and 6 amoC genes are K28504/K10945/K10946,
  as are the *Nitrosomonas europaea* and *Nitrosospira multiformis* amo genes.
- No CuMMO other than pMMO and AMO has its own KO; HMO, copper BMO, xmo, pXMO and the Thermoplasmata, Binatota and
  SAR324 enzymes are all detected by the K10944-K10946 models, which is why the tree is needed.
- The two BMOs are different enzymes: *Nocardioides* CF8 BMO is a CuMMO (no KO); KEGG bmoXYZBCD (K21317-K21322) is
  the soluble di-iron butane monooxygenase of *Thauera*.
- KEGG returned every KO in the ranges K21317-K21322, K15760-K15765 and K22353-K22362. The phenol/toluene
  2-monooxygenase KOs are not consecutive (K16242-K16246 and K16249; K16247-K16248 are other genes); dmpN (K16242)
  is the large hydroxylase subunit related to mmoX.

## Sources

- Diamond et al. 2022, ISME J 16:1348 (Thermoplasmata *Ca.* Angelarchaeales CuMMOs)
- Rochman et al. 2020, ISME J 14:714 (n-alkane xmo of Betaproteobacteria; *Solimonas*, *Hydrogenophaga*)
- Suzuki et al. 2012, Microbes Environ 27:54 (*Haliea* ETY-M and ETY-NAG: ethylene assimilation, pMMO-like emo genes)
- Murphy et al. 2021, mBio 12:e00985-21 (Binatota CuMMOs: BMO-type and TUSC-type)
- Ivanova et al. 2022, Microorganisms 10:11 (Rokubacteria xmo)
- Wang et al. 2026, ISME Commun 6:ycag151; Bay et al. 2025, Nat Commun 16:10295 (USCgamma = GTDB JACCXJ01)
- Tveit et al. 2019, PNAS (USCalpha, *Methylocapsa gorgona*)
- Daims et al. 2015; van Kessel et al. 2015, Nature (comammox)
- Knief 2015, Front Microbiol 6:1346 (pmoA clusters of uncultivated methanotrophs; amplicon set)
- Khadka et al. 2018, Front Microbiol (evolutionary history of CuMMOs)
