# genome_traits: microtrait + additional HMMs → genome × trait matrix

A clean, config-driven version of the scripts used for the all-binning genome set:

| Step | New script | Replaces | Runs on |
|---|---|---|---|
| 0 | `00_run_gtdbtk.sh` | (new) GTDB taxonomy for step 4 | Perlmutter, one node (batch job) |
| 1 | `01_run_microtrait.R` | `scripts/bins_run.microtrait.R` | Perlmutter (R env with microtrait), one node |
| 2 | `02_run_additional_hmms.sh` | `scripts/bins_run-additional-hmms.sh` | Perlmutter, one node |
| 3 | `03_hmmhits2traits.R` | `scripts/hmmhits2traits.R` | anywhere with R + microtrait |
| 4 | `04_build_trait_matrix.R` | matrix part of `scripts/prepare_analysis_inputs_traits.R` | anywhere with R |

```bash
bash    00_run_gtdbtk.sh          config/<set>.yaml      # e.g. via sbatch --wrap, see the script header
Rscript 01_run_microtrait.R       config/<set>.yaml
bash    02_run_additional_hmms.sh config/<set>.yaml      # RSCRIPT=/path/to/Rscript if Rscript is not on PATH
Rscript 03_hmmhits2traits.R       config/<set>.yaml
Rscript 04_build_trait_matrix.R   config/<set>.yaml
```

All inputs, outputs and parameters are in one YAML file (`config/`). Relative paths (keys ending in `_file`, `_files`,
`_dir`) are resolved against the config file's folder. Steps 1 and 2 skip genomes that are already done.

## What each step does

0. **GTDB taxonomy**: GTDB-Tk `classify_wf` (marker genes, skani ANI to species representatives, pplacer placement
   and RED for the rest); bacterial and archaeal summaries combined into `gtdbtk.ar53bac120.summary.tsv`, which
   step 4 reads. The data release is checked against the config (`gtdbtk.release`).
1. **microtrait** (`extract.traits`, Prodigal in `meta` mode, optimal temperature and growth rate) per genome, then
   `make.genomeset.results` → `trait_matrixatgranularity1/2/3.txt`, `hmm_matrix.txt`, `rule_matrix.txt`. Keeps
   `<id>.prodigal.faa` for step 2. Failed genomes are listed in `failed_ids.txt`.
2. **Additional HMMs**: `hmmsearch --cut_tc --noali` of `all_additional_hmms_v4.hmm` (491 models with trusted cutoffs,
   from METABOLIC, Dove et al., storage compounds and others; built for the soil-warming work) against each genome's
   proteins. Runs the searches in parallel (the old script only printed the commands).
3. **Hits → traits**: genes detected with microtrait's `detect.genes.fromdomtblout` (alignment ≥ 80% of the HMM),
   counted per genome; HMM columns renamed to their descriptive `column_header`; 73 traits added (storage compounds,
   salvage, lipases, amino acid utilization, complex carbon, halogenated compounds, ammonia scavenging, hydrogenases,
   C1, iron cycling).
4. **Trait matrix**: microtrait traits + step 3 + microtrait HMM hits + microtrait rules; optional curated pmo/amo
   calls; GTDB taxonomy; about 60 microtrait traits redefined or added (CO2 fixation, C1, N and S metabolism, ETC,
   denitrification steps, methanogenesis, chemolithotrophy); final columns from `reference/microtrait_final_columns.txt`.
   Optionally joined to a genome × sample abundance table (e.g. CoverM relative abundance).

## Files

| File | Content |
|---|---|
| `lib.R` | config reader, rule engine (`rule()`, `any_hit()`, `all_hit()`, `has()`), GTDB reader |
| `trait_rules.R` | every trait definition of steps 3 and 4, one `rule()` per trait, in the original order |
| `reference/all_additional_hmms_v4_names.txt` | the 491 HMM names (same as on Perlmutter) |
| `reference/additional_hmms_info.tsv` | HMM descriptions, from `microtrait-candidate-hmms.xlsx` (sheet `microtrait-candidate-hmms`) |
| `reference/microtrait_final_columns.txt` | the 234 trait columns of the final matrix |
| `config/floodplain_drep1514.yaml` | the 1,514 floodplain sediment dRep genomes (Perlmutter) |
| `config/check_allbinning_local.yaml` | steps 3-4 on the all-binning inputs, to check against the original outputs |

## Check against the original outputs (all-binning set, 12,898 genomes)

- Step 3 reproduces `data/additional_hmms/bins2additionaltraits.txt` exactly (565 columns, same order, every value).
- Step 4 reproduces `data/bins2traits_final.txt` (245 columns) in every column except *CO2 fixation: reductive citric
  acid pathway*. That file was made with an earlier rule in which any ofor subunit counted; the committed
  `prepare_analysis_inputs_traits.R` (and this version) requires all of oforA-D, so 7,157 genomes with a partial ofor
  set change from 1 to 0 (9,897 → 2,740 genomes with the trait).

## Differences from the original scripts

- Paths and parameters come from the config; nothing is hard-coded.
- Trait definitions are listed once, in `trait_rules.R`, instead of repeated `case_when` blocks.
- Step 3 keeps genomes with no additional-HMM hit (all zeros); before, they were missing from the table.
- `reference/microtrait_final_columns.txt` uses the renamed sMMO column (`soluble methane monooxygenase (sMMO)`,
  formerly "anaerobic methane oxidation pathway"); `data/microtrait-finalselectcolumns.txt` still has the old name.
- Not carried over: the QC exports to `~/Desktop`, the Jaffe rubisco exploration, the unused `traits` list, and the
  unfinished coverage-weighting block of `prepare_analysis_inputs_traits.R`.
- Kept as they were: trait names (including "Hemicullulose" and the doubled "Resource Use:Amino acid utilization:"
  prefix, which downstream code expects), genes, cutoffs, and rule order.

## Inputs still needed for the floodplain set

- **GTDB taxonomy** of the 1,514 genomes: step 0, GTDB-Tk 2.7.2 with GTDB r232 (the release of the rpsC GraftM package).
- **Curated pmo/amo calls** (`trait_matrix.amopmo_file`): `data/bin2amopmo.txt` was curated for the all-binning set.
  Without one, microtrait's own ammonia- and methane-oxidation calls are kept.
