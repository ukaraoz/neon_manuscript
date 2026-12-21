#!/bin/bash
### Download NCBI assemblies into a shared genome store and predict their proteins; reusable by any step.
###   input   <accessions.txt>   one accession per line, versioned: assemblies (GCA_/GCF_) or GenBank nucleotide records
###                              (e.g. an operon sequenced from a strain without a genome, AB691747.1)
###   output  <store>/<accession>.fna   assembly (NCBI datasets CLI) or nucleotide record (E-utilities)
###           <store>/<accession>.faa   assemblies: proteins from prodigal -p meta (as microtrait step 1);
###                                     nucleotide records: their annotated CDS translations (E-utilities fasta_cds_aa),
###                                     or prodigal -p meta if the record has no annotated CDS
### Genomes already in the store are skipped, so the store grows and is shared (e.g. step 6's CuMMO references).
### Accessions that fail to download are reported and skipped. Needs internet (Perlmutter login node).
### Usage: bash fetch_ncbi_genomes.sh <accessions.txt> <store> [threads]   (datasets, unzip, prodigal on PATH)
set -euo pipefail
LIST=$(realpath "$1"); S=$2; T=${3:-8}
mkdir -p "$S"; S=$(realpath "$S")
TMP=$(mktemp -d "$S/.fetch.XXXXXX"); trap 'rm -rf "$TMP"' EXIT

# 1. download missing genomes: GenBank nucleotide records (sequence + annotated proteins) one by one, assemblies in
#    batches of 50
EU=https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore
grep -v '^\s*$' "$LIST" | sort -u | { grep -v '^GC[AF]_' || true; } | while read -r a; do
  [ -s "$S/$a.fna" ] && [ -s "$S/$a.faa" ] && continue
  rm -f "$TMP/r.fna" "$TMP/r.faa"
  if curl -sf --max-time 120 "$EU&id=$a&rettype=fasta&retmode=text" -o "$TMP/r.fna" && grep -q '^>' "$TMP/r.fna"; then
    sleep 1
    curl -sf --max-time 120 "$EU&id=$a&rettype=fasta_cds_aa&retmode=text" -o "$TMP/r.faa" || true
    if ! grep -q '^>' "$TMP/r.faa" 2>/dev/null; then   # no annotated CDS: predict (partial genes allowed)
      prodigal -q -p meta -i "$TMP/r.fna" -a "$TMP/r.faa" > /dev/null
      echo "note: $a has no annotated CDS; proteins predicted with prodigal"
    fi
    if grep -q '^>' "$TMP/r.faa"; then mv "$TMP/r.fna" "$S/$a.fna"; mv "$TMP/r.faa" "$S/$a.faa"
    else echo "warning: no protein for $a"; fi
  else echo "warning: no record downloaded for $a"; fi
  sleep 1   # E-utilities: <= 3 requests/s without an API key
done
grep -v '^\s*$' "$LIST" | sort -u | { grep '^GC[AF]_' || true; } | while read -r a; do [ -s "$S/$a.fna" ] || echo "$a"; done > "$TMP/todo"
echo "$(date) $(sort -u "$LIST" | grep -c .) accessions, $(wc -l < "$TMP/todo") to download -> $S"
split -l 50 "$TMP/todo" "$TMP/batch_" 2>/dev/null || true
for b in "$TMP"/batch_*; do
  [ -s "$b" ] || continue
  rm -rf "$TMP/dl"; mkdir -p "$TMP/dl"
  datasets download genome accession --inputfile "$b" --include genome --filename "$TMP/dl/d.zip" > /dev/null 2>&1 \
    || echo "warning: datasets download reported an error for batch $(basename "$b")"
  [ -s "$TMP/dl/d.zip" ] && (cd "$TMP/dl" && unzip -oq d.zip)
  while read -r a; do
    f=$(ls "$TMP"/dl/ncbi_dataset/data/"$a"*/*.fna 2>/dev/null | head -1 || true)
    if [ -n "$f" ]; then mv "$f" "$S/$a.fna.tmp" && mv "$S/$a.fna.tmp" "$S/$a.fna"; else echo "warning: no genome downloaded for $a"; fi
  done < "$b"
done

# 2. proteins for genomes without them
sort -u "$LIST" | while read -r a; do
  if [ -s "$S/$a.fna" ] && [ ! -s "$S/$a.faa" ]; then echo "$a"; fi; done \
  | xargs -r -P "$T" -I{} sh -c 'prodigal -q -p meta -i "$0/{}.fna" -a "$0/{}.faa.tmp" > /dev/null && mv "$0/{}.faa.tmp" "$0/{}.faa"' "$S"
n=$(sort -u "$LIST" | while read -r a; do [ -s "$S/$a.faa" ] && echo; done | wc -l)
echo "$(date) $n of $(sort -u "$LIST" | grep -c .) accessions with genome + proteins in $S"
