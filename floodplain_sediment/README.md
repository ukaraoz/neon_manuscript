# floodplain_sediment

Analysis of the metagenomes (MG) and metatranscriptomes (MTX) from the Keiluweit / Fendorf East River floodplain
sediment time series, JGI GOLD studies **Gs0151851** and **Gs0141020**.

Git branch: `floodplain_sediment` (github.com/ukaraoz/neon_manuscript).
Folder: `/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment` (= `~/m4915/ersynthesis/floodplain_sediment`).

## Executive summary

- **Site and design.** Floodplain sediment from the Meander C / Pumphouse floodplain of the East River near Crested
  Butte, CO, sampled at two locations (MCB1 and MCB3), at two depths (a near-surface, generally unsaturated layer and a
  deeper layer influenced by flooding, with redoximorphic features), under flooded (early summer) and drained
  (September) conditions, in 2017, 2018 and 2019. Each year: 8 samples (2 locations x 2 depths x 2 conditions),
  sequenced in triplicate = 24 metagenomes per year.
- **Data in hand: 108 libraries.**
  - 72 metagenomes, all years: 24 from 2017 and 48 from 2018-2019.
  - 36 metatranscriptomes from 2018-2019.
- **MAGs are published** for all three years (OSTI / ESS-DIVE): 405 (2017), 478 (2018) and 436 (2019). They were
  built with metaWRAP, filtered at > 50% complete and < 10% contamination (CheckM) and classified with GTDB RS220.
  They are not dereplicated across samples.
- **GOLD is the reference for study IDs.** The OSTI records cite the two study IDs the other way round. See "Known
  issues".
- **MT annotations not downloaded.** The 36 MTX have IMG assemblies and annotations ("Annotation" analysis
  projects) and RNA-seq expression tables ("Expression - Self"), but only their reads were downloaded.

## Sample sets

GOLD IDs are from the GOLD public data export (goldData.xlsx, Nov 2023) and the GOLD biosample pages.

| Set | Libraries | Years / dates | GOLD study | JGI proposal | GOLD biosample | GOLD analysis project |
|---|---|---|---|---|---|---|
| MG 2017 | 24 (`*_j17_MG_FD`, `*_s17_MG_FD`) | 2017-06-06 (flooded), 2017-09-27 (drained) | **Gs0141020** | 503128 (Fendorf) | Gb0204371-Gb0204394 | Ga0364923-Ga0364946 |
| MG 2018-2019 | 48 (`eastriver_mg_N`) | 2018-05-28, 2018-09-22, 2019-06-15, 2019-09-23 (12 each) | **Gs0151851** | 2793 (Keiluweit) | Gb0280013-Gb0280060 | Ga0483937-Ga0483984 |
| MTX 2018-2019 | 36 (`eastriver_mt_N`) | same four dates (9 each) | **Gs0141020** | 503128 (Fendorf) | Gb0260345-Gb0260380 | Ga0456147-Ga0456182 ("Annotation") |

Sampling conditions for 2018-2019:

| Date | Condition |
|---|---|
| 2018-05-28 | flooded |
| 2018-09-22 | drained |
| 2019-06-15 | flooded |
| 2019-09-23 | drained |

Notes:
- **Separate biosamples.** Each MTX is its own GOLD/NCBI biosample, not the MG biosample. The MTX GOLD sequencing
  projects are Gp0508078-Gp0508113 and the NCBI BioSamples are SAMN182427xx-SAMN182435xx.
- **MTX-to-MG pairing.** `eastriver_mt_N` pairs with `eastriver_mg_N`. The evidence:
  - the JGI project names `eastriver mt N` and `eastriver mg N`
  - the order of the JGI project IDs
  - the collection dates in NCBI, which agree in 36/36
  
  No file states the pairing directly.
- **Missing MTX.** The 12 MGs without an MTX are all `deep_1_*`: the deep layer at location "1", at all four time
  points.
- **Sample names.** `img_metadata.txt` gives the 2018-2019 samples names of the form
  `<surf|deep>_<1|3>_<flooded|dry>_<year>_<N>`. Reading `1|3` as MCB1/MCB3 is an inference from the OSTI text; no
  source states it.

## Depths

| Year | OSTI near-surface | OSTI deep | Workbook `depth (cm)` |
|---|---|---|---|
| 2017 | 15-40 cm | 50-88 cm | per-core ranges within those intervals, e.g. 15-32, 20-39, 50-88, 64-88 |
| 2018-2019 | 30-40 cm | 70-80 cm | 30-40 (21 surf), 70-80 (24 deep), **30-70 (3)** |

- **Where the workbook depths come from.** The 2018-2019 depths were entered in the workbook (2023 or earlier) without
  a recorded source. They agree with the `surf`/`deep` labels and with OSTI.
- **The three `30-70` entries.** `eastriver_mg_11`, `_16` and `_21` (surface, location 3, 2018-05-28), and their
  MTX rows, have `30-70`, which matches neither OSTI interval. The same label appears on the ESS-DIVE co-assembly
  `ERM2_2018May28_30-70`, so it was probably carried over from there. The real interval is likely 30-40 cm, but
  check against field records.

## Published MAGs (OSTI / ESS-DIVE)

| Year | MAGs | DOI | ESS-DIVE package | GOLD study cited by OSTI |
|---|---|---|---|---|
| 2017 | 405 | 10.15485/2997557 | ess-dive-29fdb34280bb0e3-20250925T190828226 | Gs0151851 |
| 2018 | 478 | 10.15485/2997559 | ess-dive-8bcf47aff705633-20250925T190850116 | Gs0141020 |
| 2019 | 436 | 10.15485/2997556 | ess-dive-cfe28434760f259-20250925T190916710 | Gs0141020 |

- **Assembly.** The ESS-DIVE MAGs come from per-year co-assemblies of each triplicate (8 per year, MEGAHIT-style
  `k141_*` contigs), not from the IMG single-sample assemblies. One 2018 co-assembly is labelled
  `ERM2_2018May28_30-70`, which is where the workbook's `30-70` depth comes from.

- **Authors:** Rasmussen, Anderson, Keiluweit, Fendorf, Boye, Francis.
- **Contents of each dataset:**
  - a zip of MAG FASTA files
  - a CSV with quality, GTDB RS220 taxonomy and the source metagenome accession of each MAG
  - `flmd.csv` and `dd.csv`
- **Funding:** Watershed Function SFA (LBNL, DOE BER, DE-AC02-05CH11231). Part of the work was done at SLAC
  (DE-AC02-76SF00515).

## Data locations (Perlmutter)

| Data | Path |
|---|---|
| Filtered reads, MG (with the other ersynthesis MGs) | `/global/cfs/cdirs/m4915/ersynthesis/data/Filtered_Raw_Data/*.filter-METAGENOME.fastq.gz` |
| Filtered reads, MTX (36) | `/global/cfs/cdirs/m4915/ersynthesis/data/Filtered_Raw_Data/*.filter-MTF.fastq.gz` |
| IMG annotation, MG (72, one folder per IMG taxon oid) | `/global/cfs/cdirs/m4915/ersynthesis/data/IMG_Data/taxon_id/<taxon_oid>/` |
| JGI portal downloads, 2018-2019 MG and MTX (reads, QC, filter reports, MG IMG data and report tables) | `/global/homes/u/ukaraoz/m3855/data/downloads/eastriver_mg_N_2/`, `eastriver_mt_N/` (identical copy in `downloads_backup/`) |
| JGI downloads by sample, 2017 MG and 12 MTX | `/global/homes/u/ukaraoz/m3855/data/bysample/` |
| IMG IDs of the 72 MG (`sample, img_id, analysis_project_id, jgi_project_id, fastq_id`) | `/global/homes/u/ukaraoz/m3855/data/img_metadata.txt` |

## Analyses (Perlmutter, under `data/`)

| Folder | Contents | Status |
|---|---|---|
| `bins/sources/ersynthesis/` | `fasta/`: 1,671 symlinks to the ersynthesis pooled bins (comp >= 50, cont <= 25) from the 72 MG; `keiluweit_bins.tsv` | done |
| `bins/sources/ess_dive/` | the three ESS-DIVE packages (`<year>/MAGs_<year>/`, `MAG_metadata_<year>.csv`); `packages.tsv` | done |
| `bins/drep_comp50con10_ani98_fastani/` | dRep of all 2,990 genomes: CheckM lineage_wf (recomputed quality), then `-comp 50 -con 10 -pa 0.90 -sa 0.98 --S_algorithm fastANI -nc 0.10` | CheckM part-way; needs a batch rerun |
| `assemblies/` | IMG assemblies of the 72 MG: `gte1kb/` (symlinks, 5,719,646 scaffolds), `gte2kb/` (1,309,810 scaffolds); IMG proteins `faa/` (symlinks, 106.4 M), `faa_gte1kb/` (14.3 M), `faa_gte2kb/` (5.5 M) | done |
| `rpsC_hmm_compare/` | rpS3 HMMs (rpS3_Diamond2019, TIGR01009, TIGR01008, K02982) and a 2-sample comparison of their hits | done |
| `rpsC_graftm_pkg/` | GraftM package for rpsC built from GTDB r232 species representatives (46,969 references, all 34,928 genera) | references done; `graftM create` submitted |

- **rpsC HMMs.** The three bacterial-type models agree on full-length proteins; their cutoffs act mostly as length
  filters. TIGR01008 picks out archaeal (and eukaryotic) uS3. No public GraftM rpsC package exists (the laxeye "S3"
  package is actually S8, PF00410).
- **rpsC references.** See `workflow/build_rpsC_refs.sh`. GraftM uses `rpS3_Diamond2019` as the first search HMM, so
  its trusted cutoff is the one applied with `--cut_tc`.

## Files in the git branch

Branch `floodplain_sediment`, folder `floodplain_sediment/`:

- `README.md`: this file (copy of the Perlmutter README).
- `metadata/floodplain_sediment_libraries.tsv`: one row per library (72 MG + 36 MTX), built by
  `scripts/make_floodplain_sediment_metadata.R` from `ersynthesis_metadata.xlsx` and `metadata/img_metadata.txt`.
  A copy with a column-description sheet is in `metadata/` on Perlmutter and next to the master workbook (xlsx).
- `workflow/`: `fetch_gtdb_rpsC.sh`, `build_rpsC_refs.sh`, `run_graftm_create.slurm`, `compare_rpsC_hmms.py`,
  `make_assembly_subsets.sh`, `run_drep.slurm`.
- `tables/`: `assemblies_gte1kb.tsv`, `proteins_faa.tsv`, `subsets_stats.tsv`, `keiluweit_bins.tsv`,
  `ess_dive_packages.tsv`.

Large data (reads, assemblies, proteins, MAGs, reference sequences, CheckM/dRep output, the GraftM package) stay on
Perlmutter.

## Metadata

- **Library table.** `metadata/floodplain_sediment_libraries.{tsv,xlsx}`: IDs, IMG sample name, MTX-MG pair,
  triplicate group, date, condition, location, depth layer, depth, coordinates, filtered fastq and IMG data folder.
- **Master table.** `ersynthesis_metadata.xlsx`, sheet `ersynthesis_metadata`, in the synthesis folder (local).
  - Keiluweit rows have `project` = `keiluweit-floodplain_timeseries-<Gs>`, matching GOLD.
  - MTX rows are Excel rows 1070-1105 (modality `MTX`).
  - Columns `Gs`, `Ga`, `Gb` and `taxon-oid` are filled for all 108 rows.
- **MTX sources.**
  - Fastq names and bp: the JGI filter reports.
  - Ga and taxon oid: the JGI Data Portal.
  - Gb and Gs: the GOLD export.
  - Date, coordinates, depth and flooded/drained: copied from the paired MG row.

## Known issues

1. **Study IDs, OSTI vs GOLD.** The OSTI MAG records cite Gs0141020 for 2018-2019 and Gs0151851 for 2017. GOLD (web
   pages, public export and the JGI download report tables) has the opposite. This folder follows GOLD.
2. **MTX annotation not downloaded.** The MTX IMG data (assemblies, `Ga04561xx_*` annotation) and the
   `*.rnaseq_gea.txt` expression tables are on the JGI Data Portal, not on Perlmutter yet.
3. **Missing report tables for one MG.** `eastriver_mg_269_2` (downloads) has no Table 1/2. Its IDs come from GOLD:
   Gb0280030, Gs0151851.
4. **Depths.** See the depth notes above.
