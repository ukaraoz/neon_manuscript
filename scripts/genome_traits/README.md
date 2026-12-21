# genome_traits: microtrait + additional HMMs → genome × trait matrix

> **East River copy (2026-12-21).** Copied from `neon-conus_jgi/scripts/genome_traits` (working tree of 2026-12-21,
> including its uncommitted trait revisions) to redo the annotation of the 12,898 pooled East River genomes. Config:
> `config/er_pooled12898.yaml` (its header says which steps are reused and which are recomputed); outputs in
> `results/er_genome_traits/`. Changes from the NEON copy: steps 12-13 read completeness and genome size from a
> configurable `genome_info` table (`info_file`) (default: Table S5's columns) and label plots with `set_label`; the NEON config is not
> copied. The text below is the NEON documentation, unchanged.

Config-driven trait workflow for the 6,667 NEON dereplicated MAGs (`data/dereplicated_genomes/`). Ported from the
EastRiver synthesis workflow (`EastRiver/synthesis/scripts/neon_manuscript/scripts/genome_traits`), with the same
scripts, HMM set, trait rules and final columns, so the two genome sets get identical trait definitions.

| Step | Script | Replaces (NEON, `OBSOLETE/`, `obsolete/scripts/`) | Runs on |
|---|---|---|---|
| 0 | `00_run_gtdbtk.sh` | — (optional; step 4 uses Table S5's GTDB lineages by default) | Perlmutter, one CPU node |
| 1 | `01_run_microtrait.R` | `bins_run.microtrait.R` | Perlmutter (R env with microtrait), one CPU node |
| 2 | `02_run_additional_hmms.sh` | `bins_run-additional-hmms.sh` | Perlmutter, one CPU node |
| 3 | `03_hmmhits2traits.R` | the R part of `detect_hmms.remind.sh` | anywhere with R + microtrait |
| 3b | `03b_coxl_forms.R` | — (form I vs form II CoxL by active-site motif; needs step 2) | anywhere with R + Biostrings |
| 4 | `04_build_trait_matrix.R` | — | anywhere with R |
| 8 | `08_build_hyd_refs.sh` | — ([NiFe]-hydrogenase subgroup references; run once) | Perlmutter login node |
| 8b | `08b_validate_hyd_refs.sh` | — (leave-one-out validation of the step 8 references) | Perlmutter, interactive CPU node |
| 9 | `09_hyd_tree.sh` | — ([NiFe] group 1/2a subgroup placement, e.g. 1h) | Perlmutter, interactive CPU node |
| 9b | `09b_hyd_maturation.sh` | — (HypA-F maturation genes per placed genome; run by step 9 when `maturation_ko_list` is set) | Perlmutter |

## Running on Perlmutter

From this folder, with the R conda env (microtrait 1.0.0, yaml, dplyr, …):

```bash
cd /global/cfs/cdirs/m4915/neon-conus_jgi/scripts/genome_traits
source ~/bin/miniconda3/etc/profile.d/conda.sh && conda activate R
C=config/neon_drep6667.yaml
mkdir -p ../../results/genome_traits/logs
L=../../results/genome_traits/logs

# steps 1 and 2: one CPU node each (2 depends on 1's .prodigal.faa files)
j1=$(sbatch --parsable -A m4915 -q regular -C cpu -N 1 -t 08:00:00 -J mt_extract -o $L/01_%j.log \
       --wrap "source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate R; Rscript 01_run_microtrait.R $C")
j2=$(sbatch --parsable -d afterok:$j1 -A m4915 -q regular -C cpu -N 1 -t 04:00:00 -J add_hmms -o $L/02_%j.log \
       --wrap "source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate R; bash 02_run_additional_hmms.sh $C")
# steps 3 and 4: small; a login node or a shared-QOS job is enough
sbatch -d afterok:$j2 -A m4915 -q shared -C cpu -c 16 --mem 64G -t 02:00:00 -J traits -o $L/0304_%j.log \
       --wrap "source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate R; Rscript 03_hmmhits2traits.R $C && Rscript 03b_coxl_forms.R $C && Rscript 04_build_trait_matrix.R $C"
```

All inputs, outputs and parameters are in `config/neon_drep6667.yaml`. Relative paths (keys ending in `_file`,
`_files`, `_dir`) are resolved against the config file's folder. Steps 1 and 2 skip genomes that are already done, so
a job cut short by the time limit is finished by resubmitting the same command.

Timing (microtrait 1.0.0, one genome per core): a 0.2 MB genome takes ~20 s; the genomes average 3.3 MB (largest
15.7 MB).

## What each step does

0. **GTDB taxonomy** (optional): GTDB-Tk `classify_wf`; bacterial and archaeal summaries combined into
   `gtdbtk.ar53bac120.summary.tsv`. Not needed by default: step 4 reads the GTDB lineages in `data/Table_S5.tsv`
   (`GTDBtk Lineage`, all 6,667 MAGs), which are the ones in the manuscript. To use a rerun instead, point
   `trait_matrix.taxonomy_files` at the GTDB-Tk summary and set the two `taxonomy_*_col` keys to `user_genome` and
   `classification`.
1. **microtrait** (`extract.traits`, Prodigal in `meta` mode, optimal temperature and growth rate) per genome, then
   `make.genomeset.results` → `trait_matrixatgranularity1/2/3.txt`, `hmm_matrix.txt`, `rule_matrix.txt`. Keeps
   `<id>.prodigal.faa` for step 2. Failed genomes are listed in `failed_ids.txt`. Genomes without ribosomal protein
   hits get no growth-rate prediction: their `mingentime` is NA (all other results kept) and they are listed in
   `no_growthrate_ids.txt` (28 genomes; 27 of them have no GTDB classification in Table S5). Genome ids are the `.fna` names
   (some contain dots, e.g. `nmdc_wfmag-11-621zf383.2_SemiBin_0`, and are kept whole).
2. **Additional HMMs**: `hmmsearch --cut_tc --noali` of `all_additional_hmms_v4.hmm` (491 models with trusted cutoffs,
   from METABOLIC, Dove et al., storage compounds and others; built for the soil-warming work) against each genome's
   proteins. The old NEON run used `all_additional_hmms_v2.hmm`.
3. **Hits → traits**: genes detected with microtrait's `detect.genes.fromdomtblout` (alignment ≥ 80% of the HMM),
   counted per genome; HMM columns renamed to their descriptive `column_header`; 73 traits added (storage compounds,
   salvage, lipases, amino acid utilization, complex carbon, halogenated compounds, ammonia scavenging, hydrogenases,
   C1, iron cycling).
3b. **CoxL forms**: every CoxL hit (K03520, coxL_v2; trusted cutoffs, no coverage filter) typed by its active-site
   motif: form I (CO dehydrogenase, AYxCSFR) or form II (AYxGAGR, not CO oxidation) (King & Weber 2007). Step 4 calls
   aerobic CO oxidation from form I only.
4. **Trait matrix**: microtrait traits + step 3 + microtrait HMM hits + microtrait rules; GTDB taxonomy; about 60
   microtrait traits redefined or added (CO2 fixation, C1, N and S metabolism, ETC, denitrification steps,
   methanogenesis, chemolithotrophy, trace gases); trait labels relabelled by `reference/trait_renames.tsv`
   (old -> new, applied after the rules); final columns from `reference/microtrait_final_columns.txt`. Every rule and
   label change since 2026-12-18 is in `trait_revision_log.md`. Then joined to the
   CoverM MAG × metagenome relative abundance (90/95/50 thresholds; `unmapped` row dropped and each metagenome
   renormalized to 100% of mapped reads; the 657 metagenomes with no MAG passing stay all 0).

## [NiFe]-hydrogenase subgroups (steps 8-9)

The additional-HMM models `nife-group-1` and `nife-group-2ade` detect group 1 and 2a/2d/2e [NiFe]-hydrogenases but
not their subgroups. Steps 8-9 place the NEON large subunits on a reference tree to resolve them, above all group 1h
(high-affinity, oxygen-tolerant; scavenges atmospheric H2).

- References (`reference/hyd_refs/`): the classified [NiFe] large subunits of Greening et al. 2016 (ISME J 10:761,
  Table S1, in `source/`), relabelled to the HydDB subgroups (Sondergaard et al. 2016, Sci Rep 6:34212: the 2016
  Group 1a lineages Coriobacteriales, Archaeoglobales and Methanosarcinales become 1i, 1j and 1k; Metallosphaera 2a
  becomes 2e). `make_hyd_refs.R` writes the full relabelled table (`nife_lsu_greening2016.tsv`) and the curated list
  `hyd_refs.tsv` (172 sequences: up to 30 per group 1 subgroup, spread over phyla, well-characterized enzymes always
  included, plus group 2/3/4 outgroups); step 8 writes `hyd_refs.faa`, `_meta.tsv`, `_taxon.tsv`. HydDB defines
  group 1 as 1a-1k; there is no 1l reference.
- Step 9 (`hyd_tree:` config section): genomes with a group 1 or 2a/2d/2e hit (step 3) -> their proteins searched with
  all 7 [NiFe] HMMs (trusted cutoffs) -> large subunits whose best model is group 1 or 2a/2d/2e -> EPA-ng placement on
  an IQ-TREE reference tree (method of step 7, rooted on groups 3/4) -> gappa -> per protein subgroup call
  (aLWR >= 0.7), per genome `hyd_genome_calls.tsv` (`has_1h`, `has_1d`, `has_2a`, `has_anaerobic_1`).
- Step 8b validates the references: each is pruned from the tree and placed back (EPA-ng, gappa); failures are
  dropped in `reference/hyd_refs/hyd_refs_curation.tsv` (status and reason carried into `hyd_refs.tsv`; 6 dropped
  on 2026-12-03), and the per-subgroup clade check is written to `reference/hyd_refs/validation/`. 1a, 1c, 1e, 1h, 1i,
  1j, 1k and groups 2-4 are clean clades; 1d+1e nest inside 1f, and these and 1c inside a basal 1b grade (paraphyly,
  not mislabelling); 1g encloses 1h.
- Second line of evidence: genes within 5 positions of each large subunit are searched with KOfam K03620 (b-type
  cytochrome HyaC/HoxZ) and K06282/K05927 (small subunits). A 1d call needs a neighbouring cytochrome b (else group 1,
  subgroup unresolved; contig edges excepted). Cytochrome b also accompanies 1f (and 1b), so it confirms the
  membrane-bound type but does not separate 1d from 1f. `oxygen_flag` marks anaerobic-type subgroups (1a/1b/1c/1e/
  1i/1j/1k) in orders of obligate aerobes (list in `hyd.py`); flag only.
- Figures: `plot_hyd_tree.R <work_dir> <refs_dir>` (circular tree; calls by phylum).
- Group 4 tree (`hyd4_tree:` config section; run steps 8, 8b, 9 with `HYD_SECTION=hyd4_tree`): NEON proteins whose best
  [NiFe] model is group 4 placed on 141 references (`reference/hyd4_refs/make_hyd4_refs.py`: Greening 2016 4a-4f and
  3a-3d, UniProt Eha/Ehb 4h/4i, complex I NuoD/FpoD and MbxL), rooted on complex I + Mbx. Step 9b counts HypA-F
  (`hyd_maturation.tsv`). Step 4 turns both into `hyd4_h2` (section 1g; `h2_rule: lineage`, `hyp4` or `tree`), used by
  the energy-converting H2 evolution and H2 production traits. Leave-one-out: 112 of 141 references ok; 4d is the
  weakest subgroup (8 of 15 weak or wrong).

## DsrAB type: oxidative vs reductive (steps 10-11)

DsrAB (dissimilatory sulfite reductase) runs in both directions: reductively in sulfate/sulfite reducers and sulfur
disproportionators, and in reverse (rDsr) in sulfur oxidizers. The two directions belong to distinct protein families
(oxidative bacterial type, reductive bacterial type, reductive archaeal type; Muller et al. 2015 ISME J 9:1152; Diao et
al. 2023 FEMS Microbiol Rev 47:fuad058), so placing a genome's DsrA and DsrB on a typed reference tree tells the two
apart where gene content (dsrD, dsrEFH) cannot.

| Step | Script | Runs on |
|---|---|---|
| 10 | `10_build_dsr_refs.sh` | Perlmutter login node (internet: NCBI genomes) |
| 10b | `10b_validate_dsr_refs.sh` (leave-one-out check of the references) | Perlmutter, inside an allocation |
| 11 | `11_dsr_tree.sh` | Perlmutter, inside an allocation |

- References: `reference/dsr_refs/dsr_refs.tsv` (curated; type and lineage per row, with the source paper), resolved to
  pinned genomes (`dsr_refs_resolved.tsv`; GTDB rows keep only genomes that carry DsrAB) in the shared store
  `ref_data/ncbi_genomes`; built sets `dsr_refs_{A,B}.faa`, `_taxon.tsv` (taxopath `Dsr;<type>;<lineage>`), `_meta.tsv`.
  Oxidative: Chromatiaceae, Thiobacillus, Sideroxydans, Ca. Ruthia, Chlorobi, Magnetococcus, SAR324. Reductive:
  Deltaproteobacteria (incl. Desulfurivibrio, reductive-type although it oxidizes sulfide), Firmicutes, Nitrospirota
  (Thermodesulfovibrio, Ca. Sulfobium = GTDB UBA6898), Thermodesulfobacteria, Archaeoglobus, soil Acidobacteria
  (Ca. Sulfotelmatobacter, Terriglobia UBA7540), Chloroflexota MAGs. Root: reductive archaeal type (Pyrobaculum,
  Vulcanisaeta, Caldivirga).
- Queries: NEON genomes with a microtrait dsrA or dsrB hit; DsrA and DsrB placed separately (best of the dsrA/dsrB HMMs).
- Calls (`results/genome_traits/dsr_tree/dsr_genome_calls.tsv`): oxidative / reductive / mixed / unresolved, from DsrA if
  placed (else DsrB) with aLWR >= 0.7; supporting genes nearby (dsrD, dsrE/F/H [TusD/C/B-like], dsrC, dsrMKJOP, dsrL) are
  recorded, not used for the call. Figures: `plot_dsr_tree.R` -> `dsr_tree/figures/`.
- The tree calls are information for the sulfur oxidation trait; `trait_rules.R` is unchanged.

## Nitrite oxidoreductase (NxrA) vs NarG (steps 14-15)

NxrA belongs to the DMSO reductase family together with NarG and many other enzymes; the nxrA and narG HMMs do not
separate them (the nxrA HMM alone called 26 MAGs, 21 outside Nitrospirales). Step 15 places the NEON proteins on a tree
of typed reference proteins. References are single UniProt proteins rather than genomes, because one genome can carry
NXR, NarG and other relatives side by side.

| Step | Script | Runs on |
|---|---|---|
| 14 | `14_build_nxr_refs.sh` | Perlmutter login node (internet: UniProt) |
| 15 | `15_nxr_tree.sh` | Perlmutter (a few minutes; 16 threads) |

- References: `reference/nxr_refs/nxr_refs.tsv` (curated: pinned UniProt accessions, group, clade, source paper) ->
  `nxr_refs.faa`, `nxr_refs_taxon.tsv` (taxopath `Nxr;<group>;<clade>`), `nxr_refs_meta.tsv`. Groups: nxr_periplasmic
  (Nitrospira incl. comammox, Nitrospina), nxr_nitrotoga, nxr_cytoplasmic (Nitrobacter, Nitrococcus, Nitrolancea),
  anammox_nxr (not counted), narG, other_typeII (haloarchaeal NarG, PcrA, ClrA, SerA, EbdA, DdhA), outgroup (E. coli NapA,
  DmsA; root).
- Queries: proteins hitting the step-2 models `nitrite_oxidoreductase_nxrA` or `K00370` (narG) with HMM coverage >= 0.5.
- Method as steps 7, 9 and 11 (MAFFT L-INS-i, trimAl, IQ-TREE, RAxML-NG evaluate, EPA-ng, gappa assign).
- Calls (`results/genome_traits/nxr_tree/nxr_genome_calls.tsv`): nxr = 1 when a protein is placed in an NXR group with
  aLWR >= 0.7 (0.5 for nxr_periplasmic, `nxr_tree.group_min_alwr`). Step 4 joins it as `nxr_tree`, which defines the
  nitrite oxidation trait (7 MAGs; details in `trait_revision_log.md`).

## Trait variance vs number of guilds (step 12)

`12_variance_curve.R` (Perlmutter, inside an allocation; config section `variance_curve:`) follows the
Curtobacterium microTRAIT analyses (`Curto_microdiversity_microtrait_paper`): final trait matrix (count traits per Mb of
estimated genome size, Total bases / Completeness from Table S5; 0/1 traits as logical; traits constant within a subset
dropped), Wishart distance (`microtrait::calc_mixeddist`), `hclust` ward.D, and for k = 2..N-1 guilds the PERMANOVA R2
of the partition (closed form, checked against `vegan::adonis2`), for MAGs at completeness >= 50, 70, 90, 95%. Outputs in
`results/genome_traits/variance_curve/`: `variance_curves.tsv`, `variance_curve_thresholds.tsv` (guilds for 60/70/90%),
`variance_curve_all.rds`, figures.

### Step 13: guild profiles

`13_guild_profiles.R` (config section `guild_profiles:`) is the NEON version of `microtrait::define_guilds()` (the
`guildprofiles.png` figure of the microtrait README). It cuts the step 12 clustering (same trait preparation, Wishart
distance, ward.D) at the fewest guilds that explain a chosen % of inter-genome trait variance, for MAGs above a chosen
completeness, and profiles the guilds:

```
Rscript 13_guild_profiles.R config/neon_drep6667.yaml [--variance 70] [--completeness 50] [--min-guild-size 50] [--trait-sd 0.01]
```

Command-line values override the config. The number of guilds is found by bisection (cuts of one tree are nested, so
the PERMANOVA R2 grows with k). The step 12 distance (`variance_curve_all.rds`) is reused when it is newer than the
trait matrix and covers the same MAGs and traits; otherwise it is recomputed (~4 min for all 6,667 MAGs, so run the
full set inside an allocation; >= 90% completeness takes ~25 s). Outputs in
`results/genome_traits/guild_profiles/var<V>_compl<C>/`: `genome2guild.tsv` (G1 = largest guild), `guild_profiles.tsv`
(fraction of genomes per 0/1 trait; per-Mb count means min-max scaled across guilds), `guild_profiles_count_means.tsv`,
`trait_tests.tsv` (Kruskal-Wallis / chi-square across the plotted guilds, eta2[H] / Cramer's V, BH-adjusted p),
`guild_profiles.{pdf,png}` (heatmap of guilds >= min size x traits with sd > threshold, with variability, BH stars,
strategy, phylum composition and completeness), `guild_sizes.pdf`, `params.txt`. Differences from `define_guilds()`:
BH-adjusted p for the stars; phylum composition and completeness instead of growth rate / optimum temperature (not in
the NEON matrix); guilds named by size.

## Outputs (`results/genome_traits/`, not in git)

| Path | Content |
|---|---|
| `microtrait/per_genome/` | per genome: `<id>.microtrait.rds`, `.prodigal.fa/.faa`, microtrait/dbCAN/ribosomal-protein `.domtblout`, `.allfeatures.txt` |
| `microtrait/*.txt` | microtrait genome × trait (granularity 1–3), HMM and rule matrices, each with `genome_length`, `mingentime` (NA without a growth-rate prediction) and `optimumT`; `failed_ids.txt` if any genome failed; `no_growthrate_ids.txt` |
| `additional_hmms/domtblout/` | per genome additional-HMM hits |
| `additional_hmms/genome2additionaltraits.tsv` | genome × (additional HMM hit counts + 73 traits) |
| `genome_traits_final.tsv` | genome × (taxonomy + 209 final trait columns) |
| `genome_traits_full.tsv` | genome × every column before the final selection |
| `genome_traits_final_wabundance.tsv` | the final matrix joined to the abundance table (one row per MAG, one column per metagenome) |
| `logs/` | Slurm logs |

## Files

| File | Content |
|---|---|
| `lib.R` | config reader, rule engine (`rule()`, `any_hit()`, `all_hit()`, `has()`), GTDB taxonomy reader |
| `trait_rules.R` | every trait definition of steps 3 and 4, one `rule()` per trait |
| `reference/all_additional_hmms_v4_names.txt` | the 491 HMM names |
| `reference/additional_hmms_info.tsv` | HMM descriptions, from `microtrait-candidate-hmms.xlsx` |
| `reference/additional_hmms_notes.md` | planned v5 update: KOs to add (with KOfam thresholds) and KOs deferred |
| `reference/microtrait_final_columns.txt` | the 242 trait columns of the final matrix (236 as in EastRiver + 5 hydrocarbon monooxygenase traits + H2 oxidation by [NiFe] group 1/2a + 3 [NiFe] group 1 subgroup traits, 2026-12-03) |
| `config/neon_drep6667.yaml` | the NEON configuration |

## Differences from the EastRiver copy

- `read_gtdb_taxonomy()` takes the id and lineage column names (`trait_matrix.taxonomy_id_col`,
  `trait_matrix.taxonomy_classification_col`; GTDB-Tk's names by default), so Table S5 can be used directly.
- Abundance renormalization leaves all-zero metagenomes at 0 (the EastRiver version would give NaN).
- sMMO trait (`...methanotrophy:soluble methane monooxygenase (sMMO)`) requires the hydroxylase, mmoX and (mmoY or mmoZ),
  from microtrait or the v5 KOfam models; EastRiver counts any single mmoX/Y/Z/C/D hit (in NEON that was 8 lone-mmoX
  genomes, which are alkene or butane monooxygenases).
- 5 traits added from the v5 KOfam models (`Resource Acquisition:Substrate degradation:hydrocarbon oxidation:`):
  propane monooxygenase (prmA + prmC), toluene monooxygenase (tmoA + tmoE), phenol/toluene 2-monooxygenase
  (dmpN + dmpL), alkene monooxygenase (etnC + etnA), butane monooxygenase (soluble; bmoX, the only subunit modelled).
- Hydrogen metabolism by physiological role (replaces the pooled "H2 oxidation and/or production"): H2 oxidation:
  atmospheric, high affinity / aerobic, low affinity / anaerobic respiratory (chemolithoautotrophy; [NiFe] group 1
  subgroups from the step 9 tree), fermentation:H2 production, energy-converting H2 evolution, redox balancing:
  bidirectional H2 cycling (chemoorganoheterotrophy), and methanogen hydrogenases added to hydrogenotrophic
  methanogenesis; enzyme groups per trait are in the comments of trait_rules.R.
- Final columns (2026-12-03): removed the 20 traits that are 0 in every NEON genome (incl. sMMO, anammox, 3-HP and
  dicarboxylate-hydroxybutyrate CO2 fixation, acetylene/isobutanol fermentation, DMSP respiration, TMAO methanogenesis,
  uric acid transport, oxygenic/anoxygenic photosystem components) and all 24 phototrophy pigment traits.
- Near-universal traits (in >= 95% of the 6,667 NEON genomes; kept, but uninformative for comparing genomes):
  simple compound degradation:protein degradation (6,641), ion transport:metal ion transport (6,571), heat shock
  proteins (General and Specific:temperature:high, 6,475 each), free amino acids transport (6,443), xylan and
  heteroxylan breakdown (6,435).
- Count traits (50 gene-count traits, mostly "Substrate uptake: ... transport", complex carbohydrate depolymerization
  and stress tolerance) are kept as counts in the final matrix, deliberately; step 4 lists them in
  genome_traits_count_columns.txt, to analyse them separately from the 0/1 traits.
- "Mn compounds as electron donor" (chemolithoautotrophy) renamed "Resource Acquisition:Substrate degradation:Mn(II)
  oxidation": the Mn oxidase genes do not show energy conservation from Mn(II) (see Follow-up).
- Doubled prefix fixed: "Resource Use:Amino acid utilization:Ornithine/acetylornithine aminotransferase".
- Sulfur oxidation (rDsr) is called from the DsrAB tree (steps 10-11): oxidative-type DsrA/DsrB, aLWR >= 0.7.
- Curated pmo/amo calls come from step 5 (`05_make_bin2amopmo.R` -> `bin2amopmo.txt`, `trait_matrix.amopmo_file`),
  built from this dataset's HMM hits and GTDB lineages (plus the CuMMO tree, steps 6-7), not copied from EastRiver.
  Genomes without CuMMO hits get 0; candidates not yet called stay NA, and step 4 warns about them. Run step 5
  before step 4; with `amopmo_file: null` microtrait's own ammonia- and methane-oxidation calls are kept.

## Follow-up (open questions)

- **Chemolithoautotrophic Mn(II) oxidation.** The Mn(II) oxidation trait (Mn oxidase genes K06324, K22348-K22350, mostly
  multicopper oxidase families; 1,028 NEON genomes) marks Mn oxidation potential, not energy conservation: Mn oxidation
  by these enzymes is mostly not known to yield energy. Growth on Mn(II) has been shown for *Ca.* Manganitrophus
  noduliformans (Nitrospirota; Yu & Leadbetter 2020, Nature), by machinery that is not yet well defined. To investigate:
  the genes proposed for Mn(II)-driven chemolithoautotrophy in Manganitrophaceae (e.g. outer-membrane cytochrome / Cyc2-like
  and other candidate Mn oxidation complexes), whether related genomes or genes occur in the NEON MAGs (GTDB
  f__Manganitrophaceae, Nitrospirota), and whether a specific marker can define a "Mn(II) as electron donor"
  chemolithoautotrophy trait.
