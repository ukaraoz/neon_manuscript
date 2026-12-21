# Review of the trait hierarchy: Resource Acquisition and Resource Use

*Final NEON trait matrix (209 traits). Review of 2026-12-04; no changes applied yet. Genome counts are from
`results/genome_traits/genome_traits_final.tsv` (6,667 MAGs).*

The top-level split mostly holds:

- **Resource Acquisition:** getting substrates in and breaking them down.
- **Resource Use:** energy conservation.
- **Stress Tolerance.**

The biggest problems are inside Chemotrophy: several branch names are biologically wrong, and some traits sit in the
wrong strategy.

## Main problems

### 1. "Chemolithoheterotrophy" is a misnomer for anaerobic respiration (20 traits)

**DONE 2026-12-18** (16 traits relabelled via `reference/trait_renames.tsv`; see `trait_revision_log.md`).

- Lithotrophy is defined by the **electron donor**. Denitrification and sulfate, iron, arsenate and selenate
  respiration are classified by the **electron acceptor**, and soil organisms usually run them with organic donors,
  i.e. organoheterotrophically.
- DNRA, a respiration of the same kind, sits under `chemoorganoheterotrophy:anaerobic respiration`, so the same
  process type is split across two branches.
- **Fix:** one acceptor-based branch, `Resource Use:Chemotrophy:anaerobic respiration:…`, containing denitrification,
  DNRA, S, Fe, As and Se (and perchlorate/chlorite, see 5).

### 2. Methanogenesis is filed as anaerobic respiration (7 traits)

**DONE 2026-12-18** (see `trait_revision_log.md`).

- Hydrogenotrophic methanogenesis (H2 + CO2) is lithoautotrophic.
- Acetoclastic and methylotrophic methanogenesis are organotrophic.
- **Fix:** a separate `Resource Use:Chemotrophy:methanogenesis:…` branch.

### 3. "Chemolithoautotrophy" claims autotrophy the genes don't show (11 traits)

**DONE 2026-12-18** (see `trait_revision_log.md`).

- The rules detect only the oxidation of an electron donor. Carbon fixation is a separate set of traits (Calvin cycle,
  rTCA and others).
- Two examples of donors oxidized by heterotrophs:
  - thiosulfate oxidation (Sox, 1,713 genomes) is common in heterotrophs;
  - atmospheric H2 oxidation (908 genomes) is mainly a persistence strategy of heterotrophs (Actinomycetota,
    Acidobacteriota).
- **Fix:** rename the branch to `chemolithotrophy` (donor-based). Autotrophy is then read from co-occurrence with the
  CO2 fixation traits.

### 4. The "methanotrophy" bucket (13 traits) is mostly general C1 and central metabolism

**DONE 2026-12-18** (relabelled; PHB cycle removed; see `trait_revision_log.md`).

| Trait | Genomes |
|---|---|
| aerobic methane oxidation pathway | 15 |
| formaldehyde assimilation with RuMP pathway | 80 |
| H4MPT pathway | 491 |
| formaldehyde oxidation THMPT / mycothiol / direct / glutathione | 565 / 582 / 673 / 816 |
| H4F pathway | 691 |
| methanol oxidation lanthanide / calcium | 679 / 792 |
| formate oxidation | 2,089 |
| PHB cycle | 2,385 |
| formaldehyde assimilation with serine pathway | **5,386 (81%)** |

- Only aerobic methane oxidation is methanotrophy. The serine-pathway trait (81% of genomes) looks like it fires on
  general serine/glycine genes. The glutathione and mycothiol formaldehyde pathways also serve detoxification.
- **Fix:**
  - Rename the branch `C1 compounds:methylotrophy`.
  - Treat methane oxidation as energy use too; it now appears only under Acquisition.
  - Flag the serine-pathway trait as non-diagnostic, or tighten its rule.

### 5. Traits in the wrong strategy

**DONE 2026-12-18** (see `trait_revision_log.md`).

| Trait (now) | Problem | Better place |
|---|---|---|
| Acq: Perchlorate reduction, Chlorite reduction | Perchlorate is a respiratory electron acceptor; chlorite dismutase is part of that pathway | Use: anaerobic respiration |
| Acq: "Arsenite reduction for detoxification" (arsC) | ArsC reduces *arsenate* to arsenite, and it's detoxification | Stress Tolerance, as "arsenate reduction for detoxification" |
| Acq: Ammonia scavenging from urea | Same genes as Stress pH "urease system" (1,735 vs 1,828 genomes, r = 0.96) | DONE 2026-12-18: renamed "urea hydrolysis (urease)", now ureC + >= 1 structural partner from either HMM source (1,557 MAGs); "urease system" kept under Stress pH |
| Use: Salvage pathways: ATP-dependent Lon protease | Not a salvage pathway; protein quality control | Stress Tolerance (proteases already there) |
| Use: Lipid metabolism: lipases, esterases | Hydrolytic breakdown of substrates | Acq: Substrate degradation |
| Use: Fatty acid degradation, Aromatics degradation | Catabolism of substrates, at a different depth from the rest of Use | Acq: Substrate degradation (resorcinol degradation is already there) |
| Acq: Mn(II) oxidation | Not degradation (our interim placement) | Own branch, e.g. `Substrate transformation:metals`, or keep with the note |

### 6. Process traits mixed with central metabolism

**DONE 2026-12-18** (see `trait_revision_log.md`).

- Under `aerobic respiration`, the pentose phosphate pathway (oxidative 3,960; non-oxidative 2,822) and glyoxylate
  cycle (1,928) are not respiration.
- ETC complexes I–III also serve anaerobic respiration. Only complex IV (terminal oxidase) marks aerobic respiration.
- EMP and ED pathways sit under Acquisition: simple compound degradation.
- **Fix:**
  - A `central carbon metabolism` branch for PPP, TCA, glyoxylate, EMP and ED.
  - `electron transport chain` as its own branch.

## Smaller issues

**DONE 2026-12-18** (all items relabelled; osmolyte transport kept; see `trait_revision_log.md`).

- **Parent and child traits that don't nest.** The parent names suggest totals that they aren't. Rename the parents
  (e.g. "lipid transport (other)") or flatten them.

  | Parent → child | Parent genomes | Child genomes | Shared |
  |---|---|---|---|
  | lipid transport → cell membrane lipid transport | 4,595 | 381 | 110 |
  | oligosaccharide transport → disaccharide transport | 141 | 2,871 | 93 |

- **Protein degradation** is under `simple compound degradation`, but proteins are polymers. It belongs beside complex
  carbohydrate depolymerization, e.g. `polymer depolymerization:protein`.
- **Hydrocarbon traits are named by enzyme** ("propane monooxygenase") while everything else is named by process. Use
  process names (propane, toluene, phenol, alkene, butane oxidation) and keep the enzymes in the rule comments, as for
  H2.
- **Inconsistent depth and style:**
  - "fermentation:H2 production" vs "fermentation of pyruvate to …";
  - capitalised entries ("Ammonia scavenging…", "Halogenated…", "Perchlorate…") among lower-case ones;
  - "Nitrile degradation to amides" and "Ammonia scavenging from nitriles" are two steps of one pathway, named in two
    different styles.
- **N-source traits are in three places.** Ammonia scavenging (urea, cyanate, nitriles, formamide, methylamine) is
  under Degradation, assimilation under Assimilation, transporters under Uptake. Scavenging fits better under
  `Substrate assimilation:N compounds`.
- **"Amino acid utilization"** is 8 aminotransferase families, mostly present in 1,600–5,400 genomes. That is general
  amino acid metabolism, largely biosynthesis. Rename it, or treat it as near-universal.
- **Osmolyte transport** vs Stress "transport of compatible solutes": these only partly overlap (r = 0.53). Acceptable,
  but worth a cross-reference.

## One content issue (not hierarchy)

"S as terminal electron acceptor: sulfate" is present in **1,383** genomes, while the DsrAB tree calls only **33**
genomes reductive. The rule probably fires on assimilatory or shared genes (sat, apr), and needs the same tree-based fix
as sulfur oxidation.

## How to proceed

- **Relabeling (problems 1–6, most smaller issues):** renaming and moving traits changes labels and strategy grouping
  only, not genome values.
- **Content fixes, which change values:** the serine-pathway rule, sulfate respiration via the DsrAB tree, and the
  urea/urease duplicate.

Suggested order: go through these one by one, starting with 1–3 (the Chemotrophy restructure).
