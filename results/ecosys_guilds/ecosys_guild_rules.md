# ECOSYS guild rules

Default rules in `scripts/define_guilds_forecosys.R`. Counts are for the 6,216 dereplicated genomes
(`genome2ecosysguilds.tsv`, `ecosysguilds_summary.tsv`). ECOSYS populations follow `nitro.f`
(github.com/jinyun1tang/ECOSYS, commit 50573b6f); fungi (H3) are not assigned, because the genomes are bacterial and
archaeal MAGs.

| Guild column | ECOSYS population | Default rule | Dereplicated genomes | Options (switch) |
|---|---|---|---|---|
| `guild_H1_obligate_aerobes` | heterotroph N=1: respires DOC + acetate with O₂ | **heterotrophy core** & **terminal oxidase** | 1,414 | exclude H4 (`oxidase_exclusive`); exclude H2/H6/H7 (`h1_exclusive`) |
| `guild_H2_facultative_anaerobes` | heterotroph N=2: O₂, then NO₃⁻ → NO₂⁻ → N₂O → N₂ | heterotrophy core & terminal oxidase & ≥ 1 **complete denitrification step** | 379 | catalytic subunit enough for NO₃⁻ reduction, `narG` ∣ `napA` (`h2_nitrate`) |
| `guild_H4_acetogenic_fermenters` | heterotroph N=4: DOC → acetate + CO₂ + H₂, no O₂ | (PFOR: `por` ∣ `porA`&`porB` ∣ PFL: `pflD`) & (`ackA` ∣ `acdA`) & no complete heme-Cu oxidase & **not autotroph** | 404 | any fermentation product (`h4_products`); also require an H₂-evolving hydrogenase (`h4_require_h2`) |
| `guild_H5_acetotrophic_methanogens` | heterotroph N=5: acetate → ½ CH₄ + ½ CO₂ | `mcrA`&`mcrB`&`mcrG` & (`cdhA` ∣ `cdhB` ∣ `cdhC`) & any `tmtrA`–`H` & family Methanotrichaceae ∣ Methanosarcinaceae | 1 | genes only, with acetate activation instead of family (`h5_taxonomy`) |
| `guild_H6_aerobic_N2_fixers` | heterotroph N=6: like H1 + N₂ fixation | `nifH` & (`nifD` ∣ `nifK`) & heterotrophy core & terminal oxidase & **not autotroph** | 13 | require `nifH`&`nifD`&`nifK` (`h6_nitrogenase`); exclude H7 (`oxidase_exclusive`) |
| `guild_H7_anaerobic_N2_fixers` | heterotroph N=7: like H4 + N₂ fixation | `nifH` & (`nifD` ∣ `nifK`) & H4 | 17 | drop the acetate requirement, excluding methanogens and ANME (`h7_require_acetate`) |
| `guild_A1_NH4_oxidizers` | autotroph N=1: NH₄⁺ + O₂ → NO₂⁻, fixes CO₂ | curated amo call (`data/bin2amopmo.txt`; AOA + comammox) | 260 | add AOA/AOB families without an amo call (`a1_taxonomy_rescue`); also put comammox in A2 (`comammox_guild`) |
| `guild_A2_NO2_oxidizers` | autotroph N=2: NO₂⁻ + O₂ → NO₃⁻, fixes CO₂ | (`nxrA` ∣ `nxrB`) & family Nitrospiraceae & not comammox | 31 | add putative NOB: `nxrA`&`nxrB` & CO₂ fixation & terminal oxidase & not methanotroph (`a2_putative`) |
| `guild_A3_CH4_oxidizers` | autotroph N=3: CH₄ + O₂ → CO₂ + cells | curated pmo call & methanol dehydrogenase (`mxa` ∣ `xoxF`) | 24 | pmo only; pmo & known methanotroph family (`a3_rule`) |
| `guild_A5_H2trophic_methanogens` | autotroph N=5: H₂ + CO₂ → CH₄ | (`mcrA` ∣ `mcrB` ∣ `mcrG` ∣ (any `tmtrA`–`H` & (`fwdA` ∣ `ftr` ∣ `mtdch` ∣ `mer`))) & **hydrogenotrophic methanogen family** | 7 | complete `mcrABG`; previous trait call (`a5_rule`) |

## Shared building blocks

| Term | Definition |
|---|---|
| **heterotrophy core** | any of: complete EMP glycolysis (10 steps), ED pathway, maltose (maltose-specific uptake & `malQ` ∣ `jgt`), galactose, galacturonate, glucuronate, fucose, fructose (`scrK` ∣ `fruK` & fructose PTS), glycerol or resorcinol degradation |
| **terminal oxidase** | complete heme-copper oxidase (`cyoABC` ∣ `coxABC` ∣ `qoxABC` ∣ `ccoNOP`) ∣ *bd* oxidase (`cydA`&`cydB`) |
| **complete denitrification step** | NO₃⁻→NO₂⁻ (`narGHI` ∣ `napAB`), NO₂⁻→NO, NO→N₂O or N₂O→N₂, each with all its subunits |
| **not autotroph** | no `aclA`/`aclB` (rTCA cycle) & not in A1, A2 or A3 |
| **hydrogenotrophic methanogen families** | Methanospirillaceae, Methanoregulaceae, Methanomicrobiaceae, Methanocorpusculaceae, Methanoflorentaceae, Methanocellaceae, Methanobacteriaceae, Methanococcaceae, Methanocaldococcaceae, Methanosarcinaceae |
