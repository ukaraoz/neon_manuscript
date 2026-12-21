#!/bin/bash
### Build all_additional_hmms_v6.hmm = v5 + the KOfam profiles listed in additional_hmms_v6_added.tsv
### (background and decisions: additional_hmms_notes.md). Each added profile gets a TC line with its KOfam threshold
### from ko_list, written as v4 does ("TC <thr> <thr>", after CKSUM), so step 2's hmmsearch --cut_tc applies it; a KO
### without a KOfam threshold stops the build (MPnS K18049 has none and is left out). Added 2026-12-18 (Tier 2 trace
### gases): CO-releasing heme oxygenases (+ IsdG and MhuD as non-CO competitors) and C-P lyase phnGHIJKLM.
### Usage (Perlmutter): bash build_additional_hmms_v6.sh
set -euo pipefail
HERE=$(dirname "$(realpath "$0")")
V5=/global/cfs/cdirs/m4915/ref_data/additional_hmms/all_additional_hmms_v5.hmm   # step 2 set until 2026-12-18 (build_additional_hmms_v5.sh)
KOFAM=/global/cfs/cdirs/m4915/ref_data/kegg/kofamscan_052026      # KOfam May 2026: ko_list, profiles/
OUT=/global/cfs/cdirs/m4915/ref_data/additional_hmms
HMMPRESS=${HMMPRESS:-/global/homes/u/ukaraoz/bin/hmmpress}          # HMMER 3.2, as step 2's hmmsearch
mkdir -p "$OUT"; V6="$OUT/all_additional_hmms_v6.hmm"; tmp="$V6.tmp"
cp "$V5" "$tmp"
tail -n +2 "$HERE/additional_hmms_v6_added.tsv" | while IFS=$'\t' read -r ko name tier gene; do
  thr=$(awk -F'\t' -v k="$ko" '$1 == k {print $2}' "$KOFAM/ko_list")
  case "$thr" in ""|-) echo "error: no KOfam threshold for $ko" >&2; exit 1;; esac
  awk -v n="$name" -v t="$thr" '/^NAME / {print "NAME  " n; next} {print} /^CKSUM / {printf "TC    %s %s\n", t, t}' \
    "$KOFAM/profiles/$ko.hmm" >> "$tmp"
  echo "$ko -> $name  TC $thr"
done
grep '^NAME' "$tmp" | awk '{print $2}' > "$HERE/all_additional_hmms_v6_names.txt"
dup=$(sort "$HERE/all_additional_hmms_v6_names.txt" | uniq -d)
[ -z "$dup" ] || { echo "error: duplicate model names: $dup" >&2; exit 1; }
n_tc=$(grep -c '^TC ' "$tmp"); n=$(wc -l < "$HERE/all_additional_hmms_v6_names.txt")
[ "$n_tc" -eq "$n" ] || { echo "error: $n models but $n_tc TC lines" >&2; exit 1; }
mv "$tmp" "$V6"; rm -f "$V6".h3?
"$HMMPRESS" "$V6" > /dev/null
echo "$n models (all with TC) in $V6"
