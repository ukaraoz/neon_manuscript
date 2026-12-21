#!/bin/bash
### Step 10: build the DsrA/DsrB reference set used by step 11 (oxidative vs reductive DsrAB tree). Run once; the
### outputs are committed to reference/dsr_refs/ and reused.
###   input   <refs_dir>/dsr_refs.tsv            curated reference list: ref_id, source (ncbi_taxon | assembly | gtdb_taxon),
###                                              query, max_genomes, max_candidates, group (DsrAB type: oxidative |
###                                              reductive | reductive_archaeal), clade (lineage), note (source paper);
###                                              types follow Muller et al. 2015 ISME J and Diao et al. 2023 FEMS Microbiol Rev
###   output  <refs_dir>/dsr_refs_resolved.tsv   pinned accessions (new rows resolved and appended; --resolve redoes all)
###           <refs_dir>/dsr_refs_{A,B}.faa, dsr_refs_{A,B}_taxon.tsv (taxopath Dsr;<type>;<lineage>), dsr_refs_meta.tsv,
###                                              dsr_refs_used.tsv
###   genomes <dsr_tree.ref_genomes_dir>         shared genome store (fetch_ncbi_genomes.sh; prodigal -p meta proteins)
###   work    <work_dir>/refs_build/             labelled proteins, hmmsearch hits
### DsrA and DsrB: best of the microtrait dsrA/dsrB HMMs (trusted cutoffs) per protein, HMM coverage >= min_hmm_cov;
### gtdb_taxon rows keep the first <max_genomes> candidates that carry DsrAB.
### Usage (Perlmutter login node, internet needed): bash 10_build_dsr_refs.sh <config.yaml> [--resolve]
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")"); RESOLVE=${2:-}
cfg() { python "$HERE/dsr.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg dsr_tree.refs_dir); WORK=$(cfg dsr_tree.work_dir); T=$(cfg dsr_tree.threads)
G=$(cfg dsr_tree.ref_genomes_dir); MT=$(cfg dsr_tree.microtrait_hmm_file); B="$WORK/refs_build"; mkdir -p "$B"
echo "$(date) refs $REFS, genomes $G, work $B"

python "$HERE/dsr.py" resolve "$CONFIG" "$([ "$RESOLVE" = "--resolve" ] && echo all || echo new)"
awk -F'\t' 'NR > 1 {print $3}' "$REFS/dsr_refs_resolved.tsv" | sort -u > "$B/accessions.txt"
bash "$HERE/fetch_ncbi_genomes.sh" "$B/accessions.txt" "$G" "$T"
awk -F'\t' 'NR > 1 {print $1"\t"$3}' "$REFS/dsr_refs_resolved.tsv" | while IFS=$'\t' read -r rid a; do
  [ -s "$G/$a.faa" ] || continue
  sa=$(echo "$a" | sed 's/[^A-Za-z0-9._-]/_/g')
  awk -v p="REF__${rid}__${sa}__" '/^>/ {id = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", id); print ">" p id; next} {print}' "$G/$a.faa"
done > "$B/refs_proteins.faa"
cfg dsr_tree.models | tr ' ' '\n' > "$B/dsr.models"
hmmfetch -f "$MT" "$B/dsr.models" > "$B/dsr.hmm"
hmmsearch --cpu "$T" --cut_tc --noali --domtblout "$B/refs.domtblout" "$B/dsr.hmm" "$B/refs_proteins.faa" > /dev/null
python "$HERE/dsr.py" refset "$CONFIG" "$B/refs.domtblout" "$B/refs_proteins.faa"
echo "$(date) done"
