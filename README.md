# Resources

Where the inputs and derived tables for the East River synthesis / NEON
manuscript analyses live, what produced them, and how they relate.

Paths starting with `~/m4915/...` or `/global/...` are on Perlmutter (NERSC).
`~/m4915` resolves to `/global/cfs/cdirs/m4915`.
Local paths are relative to this repository unless absolute.

## Sample metadata

| | |
|---|---|
| File | `/Users/ukaraoz/Work/EastRiver/synthesis/ersynthesis_metadata.xlsx` |
| Main sheet | `ersynthesis_metadata`: 1,068 rows × 91 columns, one row per sequencing library |
| Other sheets | `binning_metadata`, `nbp`, `coverage_allcols`, `er.allreports`, `neon-binning`, `Sheet1`, `Sheet3`, `Sheet4` |
| Read by | `scripts/archive/make_fastq2traits_covweighting.R` (sequencing depth) |

Key columns in `ersynthesis_metadata`:

- `project`, `sample`, `modality`, `coassembly`
  - `modality`: MG = 950 (935 single-sample + 15 co-assemblies), MTX = 44, WGS_PB = 74.
- IMG/GOLD identifiers: `IGSN`, `Ga`, `Gb`, `taxon-oid`, `ggkbase-sample-id`, …
- `QC_and_Genome_Assembly.Filtered Data` and `….bp`: filtered FASTQ name(s) and base pairs.
  - These are comma-separated when a sample has several FASTQs.
  - They link samples to the CoverM coverage columns and give the sequencing depth used for normalization.
- Site / sampling: `sampling_date`, `latitude`, `longitude`, `altitude (m)`, `depth (cm)`, vegetation, meander, snowpit and drought-design fields.
- Soil chemistry and remote-sensing covariates: water content, extractable C/N, microbial biomass, pH, TOC/TC/N, TWI, NDWI, NDVI, …

The coverage-weighting script keeps `modality == "MG" & coassembly == 0`.

## Genomes (MAGs)

### Full pooled set: 12,898 genomes

```
~/m4915/ersynthesis/results/all-binning/pooled_bins_comp50cont25_wneoncoassembly/<id>.fa
```

- **What it contains:**
  - The union of the East River synthesis bins, NEON DAS Tool bins (including NEON co-assembly bins) and ER isolates.
  - Nominal QC is completeness ≥ 50% and contamination ≤ 25%. Not every member has been verified (see the CheckM section below).
- **Not dereplicated as a whole.** Only some projects were dereplicated on their own before pooling, and the NEON part includes the full non-dereplicated DAS Tool bin set. The project-level dRep outputs are all included:

  | project | dRep output | genomes |
  |---|---|---|
  | NEON | `neonbinning_dRep_comp50cont25` | 1,665 |
  | Slate River IMG bins | `IMG_bins_dRep_comp50cont25` | 679 |
  | river water | `riverwaterbinning_dRep_comp50cont25` | 234 |
  | shale/WHONDRS | `shale_whondrs_sharp_dRep_comp50cont25` | 174 |
  | Kivlin warming | `kivlinwarming_dRep_comp50cont25` | 101 |

  The project dRep settings were dRep `--completeness 50 --contamination 25 --S_ani 0.99 --S_algorithm ANImf`, with CheckM `lineage_wf` run inside dRep.
- **Related subsets** in the same `all-binning/` folder:
  - `pooled_bins_comp50cont10/`: 10,026 genomes, the input to the Banfield-lab dRep run below.
  - `pooled_bins_comp50cont10_wneoncoassembly/`: 10,383 genomes.
  - `pooled_bins_comp50cont25/`: 12,467 genomes (without NEON co-assemblies).
- **Abandoned dRep attempts:** `master-run-drep-allbinning50_10.sh` (output in `~/cscratch/all-binning_drep/`) ran dRep on the 10,383 set. The secondary ANI threshold went from 88% to 99%. **None of these runs finished.** They all stopped at secondary clustering. The `*.done` files exist only because the script writes them unconditionally.

### Dereplicated set: 6,216 genomes (Banfield-lab dRep)

```
~/m4915/Ulas_Preston_shared_network_folder/drep_data_tables/
~/m4915/Ulas_Preston_shared_network_folder/log/logger.log
```

- **Input:** the 10,026 genomes in `pooled_bins_comp50cont10`.
- **Command:** `dRep dereplicate --completeness 50 --contamination 10 --P_ani 0.9 --S_ani 0.99 --S_algorithm ANImf`, run on the Banfield-lab server (`/groups/banfield/.../huge_ER_mapping/dRep_pooled_bins_comp50cont10_99ANI`).
- **Tables:**
  - `genomeInfo.csv`: CheckM completeness, contamination, strain heterogeneity, length and N50 for all 10,026 genomes.
  - `Cdb.csv`: 10,022 clustered genomes, i.e. those passing QC.
  - `Wdb.csv`: **6,216 cluster winners**.
- 4 ER isolate bins (`ER_isolates_pb1_bin_10`, `pb3_bin_22`, `pb3_bin_9`, `pb5_bin_13`) fail the comp50/cont10 filter in `genomeInfo.csv`. They were dropped by dRep but are still in the 12,898 pooled set.
- These 6,216 winners are the genomes the reads were mapped to (see Coverage).

### CheckM for genomes missing from `genomeInfo.csv`

2,872 of the 12,898 genomes have no CheckM values in `genomeInfo.csv`. They were run with CheckM 1.2.4 `lineage_wf` plus `qa -o 2` (conda env `checkm_drep`):

Final results (no intermediate files), next to `Ulas_Preston_shared_network_folder`:

```
/global/cfs/cdirs/m4915/checkm_pooled_missing2872/
  genomes.txt                     # the 2,872 genomes
  chunk_0{0,1,2}                  # genome lists per chunk (1000, 1000, 872)
  run_checkm.sh, run_interactive.sh   # batch version (not used) and the interactive run (3 chunks in parallel on one node)
  out/chunk_NN.lineage_wf.tsv     # completeness / contamination
  out/chunk_NN.qa_o2.tsv          # extended QA (size, N50, GC, ...)
  logs/
```

The working folder with the CheckM intermediate files (~16 GB) is still at
`/pscratch/sd/u/ukaraoz/checkm_pooled_missing2872/` (purged eventually; not needed).
Interactive job 61248401 (account `m5259`) completed 2026-11-13 17:39; all 2,872 genomes have results.
Local copies of the CheckM tables: `data/checkm_missing2872/`.

**Merged table for all 12,898 genomes (nothing filtered):** `data/pooled_bins_checkm.tsv`, built by
`scripts/merge_checkm_pooled.R`: completeness, contamination, strain heterogeneity, length, N50,
CheckM marker lineage (new run only), the CheckM run and the file each value was read from (`source_file`),
and pass/fail flags for comp50/cont25 and comp50/cont10.
- 12,886 genomes pass completeness ≥ 50% / contamination ≤ 25%; **12 fail**: the 4 ER isolate bins
  noted above, 6 hyporheic-zone Paceibacteria/Dependentiae bins at 32–49% completeness (reduced
  CPR/DPANN-like genomes, which CheckM's marker sets tend to underestimate), `3300046366.026_sub`
  (49.9%) and `3300048573.034_sub` (contamination 30.3%).
- 2,508 of the 2,872 newly checked genomes have contamination > 10%, i.e. most are the cont10–25 bins that
  were never in the comp50/cont10 dRep run.

## Annotation (microTrait and additional HMMs)

> **Archived 2026-12-21; the microTrait annotation is being redone from scratch.** Everything built on the current
> annotation was moved, unchanged, into dated archive folders, so the paths below that point at these files are now
> under the archive:
> - scripts: `scripts/archive/microtrait_2026-12-21/` (microTrait and additional-HMM runs, `genome_traits/`,
>   `prepare_analysis_inputs_traits.R`, `make_er_drep_genome_traits.R`, `make_fastq2traits.R`,
>   `make_er_community_traits.R`, the guild and weight-by-coverage scripts and their plots);
> - data: `data/archive/microtrait_2026-12-21/` (microTrait outputs, additional HMMs, `bins2traits_final*`,
>   `bins2traitshmm_megamatrix*`, amo/pmo curation, `fastq2traits*`, `sample2traits*`;
>   `bins2additionaltraits_from-repo-root.txt` is a later, different copy that sat in the repository root);
> - results: `results/archive/microtrait_2026-12-21/` (`er_genome_traits`, `er_community_traits`, `ecosys_guilds`,
>   `guilds_wcoverage`).
>
> The AlphaSubsurface repository pulls `results/er_community_traits/ER_community_microbial_traits*.csv`; that pull
> fails until the community tables are rebuilt. `scripts/neon_microtrait_utils.R` stays in place because
> `scripts/nitrogen_focused_deepthi.R` still sources it.

**microTrait paper and supplement:** Karaoz, U., & Brodie, E. L. (2022). microTrait: A toolset for a trait-based
representation of microbial genomes. *Frontiers in Bioinformatics*, 2. https://doi.org/10.3389/fbinf.2022.918853
- Supplementary material: https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2022.918853/full#supplementary-material
- Supplementary Tables S1–S17 are one workbook (`Table1.XLSX`):
  https://www.frontiersin.org/api/v4/articles/918853/file/Table1.XLSX/918853_supplementary-materials_tables_1_xlsx/1
  — local copy: `data/microtrait_paper_supplement/Karaoz_Brodie_2022_microTrait_SupplementaryTables_S1-S17.xlsx`
  - Sheets (rows):
    `ST1.mictotrait` trait hierarchy;
    **`ST2.microtrait_hmms` (2,298): gene-level HMM annotations and cross-references — `microtrait_hmm-name`,
    `-dbxref_kegg`, `-dbxref_ec`, `-dbxref_TCDB`, `-description`, `-notes`** (use this to look up what each gene/HMM
    in a rule is);
    `ST3.microtrait_hmms_benchmark` (1,904) HMM evaluation against KEGG KOs, trusted cutoffs, F-score/TPR;
    `ST4.microtrait_rules` (1,445) rules as Boolean expressions;
    `ST5.microtrait_rule-to-traits` (975) rule → trait mapping (binary / count / count_by_substrate);
    `ST6.microtrait_substrate-torule` (173) substrate classes;
    `ST7.microtrait_traits` (326) traits by strategy, type and granularity;
    `ST8.microtrait_references` (89) references behind each trait;
    `ST9.IMG_genomeset` (10,390) and `ST10` GOLD environmental isolate genomes and their taxonomy;
    `ST11`–`ST14` FAPROTAX comparison;
    `ST15.trait2trait_correlations`; `ST16.guilds2traitprofile` and `ST17.guilds2taxonomy` guild profiles.
- Supplementary Figures S1–S4 are separate PDFs (`Image1–4.pdf`) on the supplementary-material page.

| Resource | Location | Produced by |
|---|---|---|
| microTrait outputs: HMM, rule and trait (granularity 3) matrices for the 12,898 genomes | `data/microtrait_pooled_bins_comp50cont25_wneoncoassembly/` (and `.tar.gz`); on Perlmutter: `~/m4915/ersynthesis/results/all-binning/microtrait/` | `scripts/bins_run.microtrait.R` |
| Additional HMM traits (METABOLIC-style, Fe/Mn/As, lipases, …) | `data/additional_hmms/bins2additionaltraits.txt` | `scripts/bins_run-additional-hmms.sh` → `scripts/hmmhits2traits.R` |
| Hand-curated amo/pmo calls | `data/bin2amopmo.txt` (helpers: `lineage2amopmo.txt`, `taxa_pmoamo.txt2classif*.txt`) | manual |
| GTDB-Tk taxonomy | `data/gtdbtk.ar53bac120.summary.tsv`; on Perlmutter `all-binning/gtdbtk.ar53bac120.summary.tsv` (run in 13 chunks, `all-binning/gtdb/`) | `all-binning/bins_gtdbtk-classify*.sh` |
| Final trait selection and order | `data/microtrait-finalselectcolumns.txt` | manual |

## Derived tables (in `data/`)

### `bins2traits_final.txt`: 12,898 genomes × 245 columns

- **Built by:** `scripts/prepare_analysis_inputs_traits.R` (lines ~45–447).
- **Columns:** `id` + 8 GTDB taxonomy columns + 236 traits.
- **What the script does:**
  1. Joins the microTrait trait, HMM and rule matrices with the additional HMM traits.
  2. Replaces microTrait's ammonia and methane oxidation calls with `bin2amopmo.txt`.
  3. Redefines about 50 traits as OR rules over specific gene/HMM hits (CO₂ fixation, methanotrophy, N, S, Fe, As, Mn, ETC, …).
  4. Keeps only `microtrait-finalselectcolumns.txt`.
- **Values:** 185 trait columns are 0/1 and 51 are counts.
- **Known issues:**
  - Column 190 has a duplicated prefix: `Resource Use:Amino acid utilization:Resource Use:Amino acid utilization:Ornithine/...`.
  - Several stress traits share names that differ only by parent category.
  - The genomes are **not dereplicated** (see above).
  - The methanotrophy column built from sMMO genes (`mmoXYZCD`) was mislabelled "anaerobic methane oxidation pathway".
    It was renamed "soluble methane monooxygenase (sMMO)" on 2026-11-15 (sMMO is aerobic), in
    `prepare_analysis_inputs_traits.R` and the headers of `bins2traits_final.txt`/`.xls`,
    `bins2traits_final_temp.xls` and `bins2traits_final_wcoverage.txt`. A real anaerobic methane oxidation trait
    (ANME reverse methanogenesis; NC10 with an NO-dismutase HMM) is still to be built.
- **Companions:**
  - `bins2traits_final.xls`: the same table.
  - `bins2traits_final_temp.xls`: all columns before selection.
  - `bins2traitshmm_megamatrix.txt`: the full join, for QC.
  - `bins2traitshmm_megamatrix_*.xls`: topic subsets written for manual review.

### `bins2traits_final_wcoverage.txt`: 6,216 genomes × 1,231 columns

- **Built by:** `scripts/prepare_analysis_inputs_traits.R` (lines ~452–465). The script left-joins `bins2traits_final` onto the CoverM relative-abundance matrix, so the rows are the genomes in the coverage file.
- **Rows:** exactly the 6,216 dRep winners in `Wdb.csv`.
- **Columns:**
  - 1–9: `genome` + taxonomy.
  - 10–245: the same 236 traits.
  - 246–1231: 986 sample columns, `<fastq>_mapped.sort Relative Abundance (%)`.
- **Coverage values:** CoverM *relative abundance within mapped reads*.
  - Each sample column sums to 100 over the 6,216 genomes.
  - Unmapped reads are not counted.
  - The values are not depth-normalized.
  - 17.7% of cells are zero.
- **Duplicate samples:** the 986 columns represent 977 distinct FASTQs. 9 FASTQ IDs appear twice (`52459.1.340408.*`, `52591.2.391164.*`). The archived coverage-weighting scripts keep the `.filter-METAGENOME_mapped.sort` column of each pair. `fastq2traits.txt` keeps both copies and marks the raw-read copy `use = FALSE`.

### Coverage: `ER_allgenomes_allsample_coverm.txt`

- CoverM genome-mode output: mean coverage and relative abundance for the 6,216 dereplicated genomes across 977 distinct MG FASTQs (986 columns, including the 9 duplicates noted above).
- Parsed with `read_coverm_genome()` in `scripts/misc.R`.

## Scripts that turn these into analysis inputs

- `scripts/prepare_analysis_inputs_traits.R`: builds the two `bins2traits_final*` tables.
- `scripts/make_fastq2traits.R`: builds the fastq × trait matrix `data/fastq2traits.txt` and the sample × trait matrix `data/sample2traits.txt`.
  - Both are wide matrices: an ID column (`fastq_id` or `sample`), then one column per trait. `--with_metadata` also writes `*_annotated.txt` copies with the fastq or sample information (project, bp, % reads mapped, …) before the traits.
  - Each fastq's value for a trait is the abundance-weighted mean over its genomes. Weights are CoverM relative abundance within mapped reads, so they sum to 1 in each fastq.
  - For a 0/1 trait, the value is the fraction of the mapped community that carries it. For a count trait, it is the weighted mean count per genome. Setting `binarize = TRUE` treats every trait as 0/1.
  - The weights are CoverM relative abundance, which is proportional to mean coverage. Genomes therefore count by copies (roughly cells), not by share of the DNA.
  - Setting `count_per_mbp = TRUE` divides the 51 count traits by genome size before weighting and writes `*_countpermbp.txt`. Genome size comes from `data/pooled_bins_checkm.tsv`: estimated size (length ÷ completeness) by default, or assembled length with `genome_size = "assembled"`.
  - Run it from the command line: `Rscript scripts/make_fastq2traits.R` for the default outputs, and `Rscript scripts/make_fastq2traits.R --count_per_mbp` for the per-Mbp version. `--binarize`, `--genome_size=assembled` and `--with_metadata` also work.
  - Rows of `fastq2traits.txt` are the 977 fastqs with `use` = TRUE. The 9 duplicated-name copies are left out.
  - Per-sample outputs cover 904 samples: `data/sample2relabundance.txt` (genomes × samples, one column per sample) and `data/sample2traits.txt`. Sample names are unique across projects.
  - **Committed to the repo:** `data/sample2traits.txt` and `data/sample2traits_countpermbp.txt` (904 samples × 236 traits, about 3.6 MB each). These are the only files under `data/` that are tracked.
    - The other outputs are not committed. Regenerate them with `Rscript scripts/make_fastq2traits.R` (add `--count_per_mbp` and/or `--with_metadata` as needed):
      - `fastq2traits*.txt`
      - the `*_annotated.txt` files
      - `sample2relabundance.txt` (96 MB, too large for GitHub)
    - 70 samples were sequenced in two fastqs: 60 banfield-plant_types, 9 NEON and 1 WHONDRS.
    - Their fastqs are pooled as if mapped together, each weighted by its mapped bp (fastq bp × % reads mapped).
    - Duplicated-name copies (`use` = FALSE) and the 3 fastqs without metadata are excluded.
- `scripts/make_er_community_traits.R`: builds the East River community trait table keyed by SampleSiteCode, `results/er_community_traits/ER_community_microbial_traits_countpermbp.csv` (from `sample2traits_countpermbp.txt`; `--version=raw` writes `ER_community_microbial_traits.csv` from `sample2traits.txt`). This is the microbial target table of the AlphaSubsurface prediction tasks (github.com/NicolaFalco/AlphaSubsurface, `data_repo/CO/fetch_microbialtraits.py` pulls it from here).
  - All 904 samples. The ER 2018 soil metagenomes `<SampleSiteCode>-SC-SDNA` get the soil SampleSiteCode (250; each checked on IGSN against `ersynthesis_metadata.xlsx`); every other sample keeps its sample name.
  - Drops traits that are 0 in every sample (24) and traits identical to an earlier trait in every sample (11), keeping 201. Values are copied as text.
  - A `.source.json` next to each CSV records the input commit, the soil table and its MD5, and the dropped traits. Both CSVs are committed.
- Archived: `scripts/archive/prepare_analysis_inputs_covweighting.R` (the earlier coverage-weighting script) and `scripts/archive/make_fastq2traits_covweighting.R` (its reimplementation, compared with `fastq2traits.txt`).
  - Weights are trimmed-mean coverage ÷ filtered fastq bp × 1e6, summed rather than averaged over genomes.
  - Covers 974 fastqs.
  - The output and the comparison are in `results/archive/fastq2traits_comparison/`.
  - Finding: the sum equals S × a weighted mean, where S is the fastq's total normalized MAG coverage. S varies 11-fold across fastqs and tracks % reads mapped. Once divided by S, the result agrees with `fastq2traits.txt` (median per-trait Spearman 0.98).
- `scripts/prepare_analysis_inputs-soilwarming.R`: the soil-column-warming version (different project and paths), used as the template for `prepare_analysis_inputs_traits.R` and the archived coverage-weighting script.

## ECOSYS functional guilds

- **ECOSYS model repository:** https://github.com/jinyun1tang/ECOSYS
  (microbial guilds: `f77src/ecosys_core/nitro.f`, functional type `N` × organic-matter complex `K`;
  heterotrophs K=0–4: 1 obligate aerobes, 2 facultative anaerobes/denitrifiers, 3 fungi, 4 acetogenic fermenters,
  5 acetotrophic methanogens, 6 aerobic N₂ fixers, 7 anaerobic N₂ fixers; autotrophs K=5: 1 NH₄⁺ oxidizers,
  2 NO₂⁻ oxidizers, 3 CH₄ oxidizers, 5 hydrogenotrophic methanogens)
  ECOSYS N = 4 (acetogenic fermenters), as coded in `nitro.f`: strictly anaerobic (no O₂ uptake; O₂ inhibition
  `OXYI`, L256), ferment DOC to 67% acetate + 33% CO₂ + H₂ (0.111 × respired C), growth efficiency lowered by
  accumulating H₂ and acetate (L793–800). Full annotation with line numbers and parameters is in the guild-key
  comments of `scripts/define_guilds_forecosys.R`.
- **EcoSIM (a spin-off of ECOSYS) repository:** https://github.com/EcoSIM-model/EcoSIM
- **Genome-to-ecosystem (microTrait → DEBmicroTrait → ecosys) application:** Li, Z., Riley, W. J., et al. (2025).
  A framework for integrating genomics, microbial traits, and ecosystem biogeochemistry. *Nature Communications*.
  https://doi.org/10.1038/s41467-025-57386-5
  - Code and data: Zenodo https://doi.org/10.5281/zenodo.14219121 (v3); `Model_analysis.zip` → `Model_analysis/ecosys_model/`
    (Fortran 77 ecosys source, `make` build) and `ecosys_model_runs/` (Stordalen fen, bog, palsa).
  - This ecosys snapshot is **not** any version of `jinyun1tang/ECOSYS` (compared 2026-11-15 against all six GitHub
    versions of `nitro.f`, 2021–2025: ~1,400 differing code lines each). **The guilds are the same**: identical
    guild comments and identical guild (`N`) branch conditions in `nitro.f` (heterotrophs N = 1–7 on substrate complexes
    K = 0–4: woody litter, non-woody litter, manure, POC, humus; autotrophs K = 5: N = 1, 2, 3, 5); the code differs in
    substrate-complex (`K`) handling (e.g. more litter-specific `K.LE.2` branches on GitHub), in how autotrophs are seeded
    (GitHub: `OMCA` = 0.06/0.02/0.01/–/0.01 of initial biomass to NH₄⁺/NO₂⁻/CH₄ oxidizers/–/H₂ methanogens; the Zenodo
    `starts.f` initializes only K = 0–4), and in default kinetics and initial guild fractions, e.g.
    max. specific rates `VMXO/VMXF/VMXM/VMXH/VMXN/VMX4/VMXC` = 0.10/0.10/0.10/0.125/0.125/0.10/0.10 (GitHub
    0.125/0.125/0.125/0.375/0.25/0.375/0.125) and initial heterotroph fractions `OMCF` = 0.60/0.05/0.30/0.0125 ×4
    (GitHub 0.20/0.20/0.30/0.20/0.05/0.025/0.025). The `Bog/Vm_Km_Agg` run ships its own `ecosys.x` that differs from
    the archived build; its source is not included.
  - Supplementary Data File 2 (functional-group mapping rules by microTrait; 11 groups, as traits, rules and
    gene-level definitions): `data/LiEtAl2025_supplement/Supplementary Data File 2_Functional group mapping rules by microTrait.xlsx`.
    Its 12 "heterotroph" rule definitions are identical to `microtrait::rules` (checked 2026-11-15).
- **Example ECOSYS application (microbial guilds incl. acetoclastic/hydrogenotrophic methanogens,
  methanotrophs, fermenters, aerobic heterotrophs; Stordalen Mire and Utqiaġvik simulations):**
  Chang, K.-Y., Riley, W. J., Crill, P. M., Grant, R. F., & Saleska, S. R. (2020). Hysteretic temperature
  sensitivity of wetland CH₄ fluxes explained by substrate availability and microbial activity.
  *Biogeosciences*, 17, 5849–5860. https://doi.org/10.5194/bg-17-5849-2020
  - Paper: https://bg.copernicus.org/articles/17/5849/2020/
  - Discussion (preprint bg-2020-177, referee and author comments): https://bg.copernicus.org/articles/17/5849/2020/bg-17-5849-2020-discussion.html
  - Supplement to the preprint: https://bg.copernicus.org/preprints/bg-2020-177/bg-2020-177-supplement.pdf
  - Supplement to the final article: https://bg.copernicus.org/articles/17/5849/2020/bg-17-5849-2020-supplement.pdf
- `scripts/define_guilds_forecosys.R` assigns each of the 12,898 pooled genomes to ECOSYS functional guilds
  (0/1 calls; nothing filtered). Rules were evaluated on the 6,216 dRep winners. Each guild section documents the
  ECOSYS basis (`nitro.f` lines), the genome rule, the counts behind it and its switches. Fungi (H3) are not called.

  | guild | ECOSYS population | default rule | winners |
  |---|---|---|---|
  | H1 | obligate aerobes | heterotrophy core (sugar/acid catabolism) & complete terminal oxidase (heme-Cu or *bd*) | 1,414 |
  | H2 | facultative anaerobes | H1 & ≥ 1 complete denitrification step | 379 |
  | H4 | acetogenic fermenters | (PFOR ∣ PFL) & (`ackA` ∣ `acdA`) & no heme-Cu oxidase & not autotroph (no `aclAB`; not A1–A3) | 404 |
  | H5 | acetotrophic methanogens | `mcrABG` & CODH/ACS & `mtr` & family Methanotrichaceae/Methanosarcinaceae | 1 |
  | H6 | aerobic N₂ fixers | `nifH` & (`nifD` ∣ `nifK`) & H1 & not autotroph | 13 |
  | H7 | anaerobic N₂ fixers | `nifH` & (`nifD` ∣ `nifK`) & H4 | 17 |
  | A1 | NH₄⁺ oxidizers | curated amo call (`bin2amopmo.txt`): AOA + comammox | 260 |
  | A2 | NO₂⁻ oxidizers | `nxrA` ∣ `nxrB` & family Nitrospiraceae & not comammox | 31 |
  | A3 | CH₄ oxidizers | curated pmo call & methanol dehydrogenase (`mxa` ∣ `xoxF`) | 24 |
  | A5 | H₂-trophic methanogens | methanogen genes & hydrogenotrophic methanogen family | 7 |

- **Final guild columns in the outputs** are named `guild_H1_obligate_aerobes`, `guild_H2_facultative_anaerobes`,
  `guild_H4_acetogenic_fermenters`, `guild_H5_acetotrophic_methanogens`, `guild_H6_aerobic_N2_fixers`,
  `guild_H7_anaerobic_N2_fixers`, `guild_A1_NH4_oxidizers`, `guild_A2_NO2_oxidizers`, `guild_A3_CH4_oxidizers` and
  `guild_A5_H2trophic_methanogens`, both in the script and in the outputs. Columns without the `guild_` prefix
  (e.g. `H1_obligate_aerobes`, `H4_fermenters_altproducts`) are alternative definitions.
- **Switches** (top of each section; defaults keep overlap between guilds): `h2_nitrate`, `h4_products`,
  `h4_require_h2`, `h5_taxonomy`, `h6_nitrogenase`, `h7_require_acetate`, `oxidase_exclusive` and `h1_exclusive`
  (exclusivity between H1/H4 and H6/H7, and of H1 vs H2/H6/H7), `a1_taxonomy_rescue`, `comammox_guild`,
  `a2_putative`, `a3_rule`, `a5_rule`. Every alternative is also written as its own column.
- **Section order:** 3 previous calls; 3b–3d heterotrophy core, H1, H2; 4a–4c A1–A3 (before H4–H7, whose
  not-autotroph exclusion uses them); 5a–5f H4, H5, H6, H7, exclusivity options, A5; 6 summary.
- **Previous calls** (section 3; archived NEON-only rules, Li et al. 2025 style) are still computed inside the script for comparison, but not written to the outputs:
  ETC, heterotroph, fermentation, denitrification, ammonia/nitrite/methane oxidation, nitrogen fixation,
  aerobic/anaerobic diazotroph, acetoclastic/hydrogenotrophic methanogenesis. Main problems they had: "ETC" = any of
  complexes I–IV (98% of genomes), `nxr` hits in 86 families for nitrite oxidation, Actinomycetota copper
  monooxygenases without methanol dehydrogenase as methane oxidizers, ANME and *Methanothrix* as hydrogenotrophic
  methanogens.
- Outputs (`results/ecosys_guilds/`):
  - `genome2ecosysguilds.tsv`: 12,898 genomes × 414 columns: taxonomy, CheckM completeness/contamination
    and pass flags, dRep-winner flag, genome length, min. generation time, optimum temperature, guild calls
    (final, variants, components with prefixes such as `ferm:`, `tox:`, `nfix:`, `a1:`–`a5:`), and the traits,
    rules (`rule:` prefix) and genes (`gene:` prefix) behind them. The previous calls are not written to the outputs.
  - `ecosysguilds_summary.tsv`: one row per guild column, with `role` (final / variant / component),
    the ECOSYS guild and name, and counts for the dRep winners and all genomes.
  - `ecosys_guild_key.tsv`: ECOSYS guild ↔ `nitro.f` lines ↔ Li et al. group ↔ output column.
  - `heterotrophy_core_vs_LiEtAl.tsv`, `heterotrophy_core_sensitivity_winners.tsv`: heterotrophy core checks.
  - `ecosys_guild_web.html` / `.png`: substrate and product links among the ECOSYS guilds, drawn only from `nitro.f`.

## Caveats when combining resources

- **The two trait tables cover different genomes.** `bins2traits_final.txt` (12,898; comp50/cont25; redundant) and `bins2traits_final_wcoverage.txt` (6,216; comp50/cont10; dereplicated) are not the same genome set. Per-genome statistics should normally use the 6,216.
- **Sort ID lists with the same collation** (`LC_ALL=C sort`) on both machines before comparing local (macOS) and Perlmutter lists with `comm`. Mixed locales give false mismatches.
