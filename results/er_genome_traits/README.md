# results/er_genome_traits

Outputs of `scripts/genome_traits/` for the 12,898 pooled East River genomes (config
`scripts/genome_traits/config/er_pooled12898.yaml`). Started 2026-12-21; the earlier annotation is archived in
`*/archive/microtrait_2026-12-21/`.

## Reused (not recomputed)

`microtrait/` (step 1): copied unchanged from `data/archive/microtrait_2026-12-21/microtrait_pooled_bins_comp50cont25_wneoncoassembly/`. microtrait 1.0.0, `extract.traits`
(type genomic, Prodigal meta mode, optimum temperature and growth rate), run on Perlmutter in 2026-05; the per-genome
`.microtrait.rds` and `.prodigal.faa` files remain in
`/global/cfs/cdirs/m4915/ersynthesis/results/all-binning/microtrait/pooled_bins_comp50cont25_wneoncoassembly_isolates/`
(12,898 each). Not in git (rule_matrix.txt is over GitHub's 100 MB limit).

| file | bytes | md5 |
|---|---|---|
| hmm_matrix.txt | 48213178 | 3144515cec41d183e7782dc09836539d |
| rule_matrix.txt | 110516895 | a067a1303b5264c42b8fd48635000d50 |
| trait_matrixatgranularity1.txt | 1928231 | b1036e9114acb0f9feaf4a4ee51963f2 |
| trait_matrixatgranularity2.txt | 3545753 | 5efaddf49881d03ac9514eb031ad36d7 |
| trait_matrixatgranularity3.txt | 5851341 | 53fd0d18d4929b294bb97bbc9f1f2abf |

## Recomputed

GTDB-Tk (r232; the old taxonomy was r207), additional HMMs (v6; the old run used v4), and steps 3-15: see the config header.
