#!/bin/bash
### Step 6: build the CuMMO (pmo/amo/hmo) reference protein set used by step 7. Run once; the outputs are committed to
### reference/cummo_refs/ and reused, so the tree can be rebuilt without downloading anything.
###   input   <refs_dir>/refs.tsv           curated reference list: ref_id, source (ncbi_taxon | assembly | gtdb_taxon |
###                                         genbank: comma-separated nucleotide records, e.g. an operon without a genome),
###                                         query, max_genomes, max_candidates (gtdb_taxon: genomes scanned; default
###                                         max_genomes x gtdb_oversample), group (PMO|AMO|HMO|OTHER|UNKNOWN|CONTEXT|OUTGROUP),
###                                         clade, note
###           <refs_dir>/cummo_models.tsv   CuMMO HMMs (extra HMMs + microtrait) and the subunit (A/B/C) each detects
###           <refs_dir>/refs_amplicons.tsv optional, same columns: curated pmoA/amoA amplicons (partial subunit A genes,
###                                         source genbank) of uncultivated clusters without genomes; built as a separate
###                                         set so the main reference trees stay full-length
###   output  <refs_dir>/<set>_resolved.tsv pinned accessions per set; rows added to <set>.tsv are resolved and appended,
###                                         pinned rows are kept (--resolve redoes every row)
###           <refs_dir>/cummo.hmm          the CuMMO HMMs, fetched from the extra-HMM file and microtrait's HMM db
###           <refs_dir>/cummo_refs_{A,B,C}.faa, cummo_refs_meta.tsv, cummo_refs_taxon.tsv, cummo_refs_used.tsv
###           <refs_dir>/cummo_amplicons_{A,B,C}.faa, _meta.tsv, _taxon.tsv, _used.tsv   (if refs_amplicons.tsv exists)
###   genomes <ref_genomes_dir>/<accession>.fna, .faa   shared genome store (ref_data, outside this workflow), filled by
###                                         fetch_ncbi_genomes.sh (NCBI datasets CLI; proteins: prodigal -p meta, as step 1)
###   work    <work_dir>/refs_build/        HMM lists, labelled reference proteins, hmmsearch hits (not committed)
### gtdb_taxon rows list GTDB genomes (representatives first) and keep the first <max_genomes> that carry a CuMMO;
### hits: cummo.py extract.
### Usage (Perlmutter login node, internet needed): bash 06_build_cummo_refs.sh <config.yaml> [--resolve]
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"   # tools + python with pyyaml
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")"); RESOLVE=${2:-}
cfg() { python "$HERE/cummo.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg cummo_tree.refs_dir); WORK=$(cfg cummo_tree.work_dir); T=$(cfg cummo_tree.threads)
EXTRA_HMM=$(cfg additional_hmms.hmm_file); MT_HMM=$(cfg cummo_tree.microtrait_hmm_file)
G=$(cfg cummo_tree.ref_genomes_dir); B="$WORK/refs_build"; mkdir -p "$G" "$B"
echo "$(date) refs $REFS, genomes $G, work $B"

# 1. CuMMO HMMs
awk -F'\t' 'NR > 1 && $2 == "additional_hmms" {print $1}' "$REFS/cummo_models.tsv" > "$B/extra_models"
awk -F'\t' 'NR > 1 && $2 == "microtrait" {print $1}' "$REFS/cummo_models.tsv" > "$B/mt_models"
{ hmmfetch -f "$EXTRA_HMM" "$B/extra_models"; hmmfetch -f "$MT_HMM" "$B/mt_models"; } > "$REFS/cummo.hmm"
echo "$(grep -c '^NAME' "$REFS/cummo.hmm") HMMs in cummo.hmm"

# 2. per reference set: resolve (once), genomes/records into the shared store, labelled proteins
#    REF__<ref_id>__<accession>__<protein>, CuMMO hits -> reference set
SETS="refs"; [ -s "$REFS/refs_amplicons.tsv" ] && SETS="refs refs_amplicons"
for set in $SETS; do
  echo "== $set"
  python "$HERE/cummo.py" resolve "$CONFIG" "$set" "$([ "$RESOLVE" = "--resolve" ] && echo all || echo new)"
  awk -F'\t' 'NR > 1 {print $3}' "$REFS/${set}_resolved.tsv" | sort -u > "$B/${set}_accessions.txt"
  bash "$HERE/fetch_ncbi_genomes.sh" "$B/${set}_accessions.txt" "$G" "$T"
  awk -F'\t' 'NR > 1 {print $1"\t"$3}' "$REFS/${set}_resolved.tsv" | while IFS=$'\t' read -r rid a; do
    [ -s "$G/$a.faa" ] || continue
    sa=$(echo "$a" | sed 's/[^A-Za-z0-9._-]/_/g')
    awk -v p="REF__${rid}__${sa}__" '/^>/ {id = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", id); print ">" p id; next} {print}' "$G/$a.faa"
  done > "$B/${set}_proteins.faa"
  hmmsearch --cpu "$T" -E 1e-5 --noali --domtblout "$B/${set}.domtblout" "$REFS/cummo.hmm" "$B/${set}_proteins.faa" > /dev/null
  python "$HERE/cummo.py" extract "$CONFIG" "$B/${set}.domtblout" "$B/${set}"
  python "$HERE/cummo.py" refset "$CONFIG" "$B/${set}.hits.tsv" "$B/${set}_proteins.faa" "$set"
done
echo "$(date) done"
