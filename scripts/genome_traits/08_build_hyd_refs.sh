#!/bin/bash
### Step 8: build the [NiFe]-hydrogenase large-subunit reference set used by step 9 (subgroup tree). Run once; the
### outputs are committed to reference/hyd_refs/ and reused.
###   input   <refs_dir>/hyd_refs.tsv                curated reference list (ref_id, source, accession, subgroup, group,
###                                                  role, organism, phylum, order, length, note); made by
###                                                  reference/hyd_refs/make_hyd_refs.R from Greening et al. 2016 ISME J
###                                                  Table S1, relabelled to the HydDB 2016 subgroups (1a-1k, 2a-2e, ...)
###           <refs_dir>/nife_lsu_greening2016.tsv   the classified sequences of that table (source of the sequences)
###   output  <refs_dir>/hyd_refs.faa, hyd_refs_meta.tsv, hyd_refs_taxon.tsv (taxopath HydNiFe;group<N>;<subgroup>)
### Selenocysteine (U, [NiFeSe] variants) is written as Cys (C) for the aligners and tree programs.
### Rows with source "ncbi_protein" are fetched from NCBI by protein accession (E-utilities; internet needed).
### Usage (Perlmutter login node): bash 08_build_hyd_refs.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"   # python with pyyaml
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
HYD_SECTION=${HYD_SECTION:-hyd_tree} python "$HERE/hyd.py" refset "$CONFIG"
