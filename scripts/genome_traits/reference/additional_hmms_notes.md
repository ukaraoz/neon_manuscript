# Additional HMMs: planned update (v4 -> v5)

The v4 file (`all_additional_hmms_v4.hmm`, 491 models) has no KOs for sMMO mmoX/Y/Z/C, for the new KEGG amoA
(K28504), or for the soluble di-iron monooxygenases (SDIMOs) that the mmoX HMM can cross-hit. Background:
`../monooxygenases.md`. Thresholds and score types below are from KOfam's `ko_list`
(`/global/cfs/cdirs/m4915/ref_data/kegg/kofamscan_052026/`, May 2026 release), checked 2026-12-02.

Step 2 runs `hmmsearch --cut_tc`, so every model needs a TC line. v4 writes KOfam thresholds as `TC <thr> <thr>;`
(same value for sequence and domain cutoffs); new models follow that convention.

## To add (decided 2026-12-02)

### Tier 1: CuMMO and sMMO

| KO | Model name | Gene | Threshold | Score type |
|---|---|---|---|---|
| K28504 | K28504 | amoA (ammonia monooxygenase A; KEGG split from K10944) | 273.23 | domain |
| K10944 | K10944_pmoA | pmoA (2026 model, pmoA only) | 353.03 | full |
| K16157 | K16157 | mmoX (sMMO hydroxylase alpha) | 1168.70 | full |
| K16158 | K16158 | mmoY (beta) | 556.63 | full |
| K16159 | K16159 | mmoZ (gamma) | 212.97 | full |
| K16161 | K16161 | mmoC (reductase) | 407.67 | full |

The 2026 K10944 gets a new name (confirmed 2026-12-02) because v4 already has a model named `K10944`: the older combined amoA/pmoA model
(TC 133.57), which is kept.

### Tier 2: other SDIMOs (to tell sMMO from mmoX cross-hits)

| Enzyme | KO | Gene | Threshold | Score type |
|---|---|---|---|---|
| propane 2-monooxygenase | K18223 | prmA (large subunit) | 746.93 | full |
| | K18224 | prmC (small subunit) | 424.80 | full |
| | K18225 | prmB (reductase) | 391.07 | full |
| | K18226 | prmD (coupling protein) | 100.93 | full |
| phenol/toluene 2-monooxygenase | K16249 | dmpK (P0) | 58.63 | full |
| | K16243 | dmpL (P1) | 305.60 | full |
| | K16244 | dmpM (P2) | 84.07 | full |
| | K16242 | dmpN (P3, large hydroxylase subunit) | 449.57 | full |
| | K16245 | dmpO (P4) | 77.40 | domain |
| | K16246 | dmpP (P5, reductase) | 392.37 | full |
| toluene monooxygenase | K15760 | tmoA | 300.50 | full |
| | K15761 | tmoB | 41.83 | domain |
| | K15762 | tmoC (ferredoxin) | 94.43 | domain |
| | K15763 | tmoD | 80.10 | full |
| | K15764 | tmoE | 308.73 | domain |
| | K15765 | tmoF (reductase) | 325.17 | full |
| alkene monooxygenase (etn) | K22353 | alpha subunit | 946.47 | full |
| | K22354 | beta subunit | 389.87 | domain |
| | K22355 | coupling protein | 141.23 | full |
| | K22356 | reductase | 618.73 | full |
| butane monooxygenase (soluble) | K21317 | alpha subunit | 938.73 | full |
| | K21321 | regulatory protein | 135.03 | full |

## Deferred: Tier 3 (consider later)

These KOs have no KOfam threshold (`-` in `ko_list`). With `--cut_tc` they would need a cutoff set by hand, which
risks false positives among SDIMO paralogs, so they are not added now. Revisit if the lone-mmoX hits stay unexplained
after Tier 2, or if alkene/butane oxidation becomes a trait of interest; a cutoff could then be calibrated on known
genomes (e.g. *Thauera butanivorans* for bmo, *Rhodococcus*/*Xanthobacter* for the alkene amo).

| Enzyme | KO | Gene |
|---|---|---|
| butane monooxygenase (soluble) | K21318 | beta subunit |
| | K21319 | gamma subunit |
| | K21320 | reductase |
| | K21322 | hypothetical assembly protein |
| alkene monooxygenase (amo type) | K22357 | alpha subunit |
| | K22358 | beta subunit |
| | K22359 | gamma subunit |
| | K22360 | ferredoxin subunit |
| | K22361 | effector subunit |
| | K22362 | ferredoxin reductase |

## Location (decided 2026-12-02)

v5 goes under m4915 `ref_data`: `/global/cfs/cdirs/m4915/ref_data/additional_hmms/all_additional_hmms_v5.hmm`
(new folder, one per resource as for `kegg/`, `gtdb/`). v4 stays where it is, in the soil-warming project space:
`/global/homes/u/ukaraoz/m3523/bgbgc_sfa/blodgett/soil_warming_omics/binning/additional_hmms/hmm_select/`.

## Rerun (decided 2026-12-02)

Full clean rerun of step 2 with v5 (not a search with the new models only). The v4-based outputs of steps 2-7
(`additional_hmms/`, `bin2amopmo.txt`, `pmoA_tree_targets.txt`, `cummo_tree/`) were deleted on 2026-12-02; step 1
(`microtrait/`) is kept, as it does not use this file. Config changes for v5: `hmm_file`, `names_file`
(`all_additional_hmms_v5_names.txt`), `domtblout_suffix` (`.all_additional_hmms_v5.domtblout`).

## Build (2026-12-02)

`build_additional_hmms_v5.sh` (KO list: `additional_hmms_v5_added.tsv`) wrote
`/global/cfs/cdirs/m4915/ref_data/additional_hmms/all_additional_hmms_v5.hmm`: 519 models (v4's 491 unchanged and in
the same order, then the 28 KOfam profiles), each with a TC line; pressed with HMMER 3.2 (as step 2's hmmsearch).
Model names: `all_additional_hmms_v5_names.txt`. Config points to v5.

Test (hmmsearch --cut_tc, subunit A, full-sequence bit scores; TC: K28504 273.23, K10944_pmoA 353.03, old K10944 133.57):

| Genome | Lineage | K28504 (amoA) | K10944_pmoA | old K10944 |
|---|---|---|---|---|
| 3300060729_s20 | Nitrososphaerales (archaeal AMO), 217 aa | 265.6 (below TC) | - | 175.2 |
| 3300080942_s80 | Nitrospirales, comammox clade B (GTDB g__Palsa-1315; bacterial AMO) | 358.3 | 287.4 (below TC) | 323.5 |
| 3300061641_s74 | *Methylocystis* (pMMO) | 284.0 (passes TC) | 373.7 | 368.8 |

So the new A-subunit models do not separate AMO from PMO by presence alone: K28504 misses this archaeal amoA and
passes on *Methylocystis* pmoA. Comparing the two scores on the same protein (higher = call) does separate all three;
the old K10944 stays the family-level detector. The same *Methylocystis* genome also passes K16161 (mmoC, 418.5 vs TC
407.67): the sMMO reductase belongs to a broad reductase family, so mmoC alone is not sMMO evidence.

## Still open

- Done: 28 rows in `additional_hmms_info.tsv` (order 554-581, class1 `KOfam_2026`; class3 `Methane metabolism`,
  `Nitrogen cycling:Ammonia Oxidation`, or `Hydrocarbon oxidation:<enzyme>`; gene symbols checked against KEGG).
- After v5: step 5 columns (K28504, K10944_pmoA, sMMO KOs, SDIMO families),
  and K28504 + K10944_pmoA in `cummo_refs/cummo_models.tsv`.

## Future: methylphosphonate synthase (MPnS, KOfam K18049), noted 2026-12-18

Not in v6: KOfam gives K18049 no threshold. MPnS makes methylphosphonate, the substrate that C-P lyase (phnGHIJKLM, in
v6) cleaves to release CH4; a "methylphosphonate producer" trait would complement the C-P lyase trait (known producers:
Nitrosopumilus, some SAR11; Metcalf et al. 2012 Science 337:1104; Born et al. 2017 PNAS). To add it: set our own trusted
cutoff, calibrated on the published MPnS sequences and the HEPD/other 2-His-1-carboxylate relatives that must score
below it, then add it to the next HMM set.
