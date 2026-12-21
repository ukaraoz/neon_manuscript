#!/bin/bash
### Step 14: build the NxrA reference set used by step 15 (nitrite oxidoreductase vs NarG and other DMSO reductase
### family members). Run once; outputs are committed to reference/nxr_refs/ and reused.
###   input   <refs_dir>/nxr_refs.tsv   curated: ref_id, accessions (UniProt, comma-separated), group, clade, note
###   output  <refs_dir>/nxr_refs_uniprot.faa (as downloaded), nxr_refs.faa, nxr_refs_taxon.tsv (Nxr;<group>;<clade>),
###           nxr_refs_meta.tsv
### References are single proteins, not genomes: a genome can carry NXR and NarG or other relatives side by side.
### Usage (Perlmutter login node, internet needed): bash 14_build_nxr_refs.sh <config.yaml>
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
REFS=$(python "$HERE/nxr.py" cfg "$CONFIG" nxr_tree.refs_dir)
acc=$(awk -F'\t' 'NR > 1 {print $2}' "$REFS/nxr_refs.tsv" | tr ',' '\n' | sed 's/ //g' | sort -u)
q=$(echo "$acc" | sed 's/^/accession:/' | paste -sd' ' - | sed 's/ / OR /g')
curl -sf -m 300 -G "https://rest.uniprot.org/uniprotkb/stream" --data-urlencode "query=$q" --data-urlencode "format=fasta" \
  > "$REFS/nxr_refs_uniprot.faa"
python "$HERE/nxr.py" refs "$CONFIG" "$REFS/nxr_refs_uniprot.faa"
