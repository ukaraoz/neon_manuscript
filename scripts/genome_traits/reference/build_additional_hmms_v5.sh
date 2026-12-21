#!/bin/bash
### Build all_additional_hmms_v5.hmm = v4 + the KOfam profiles listed in additional_hmms_v5_added.tsv
### (background and decisions: additional_hmms_notes.md). Each added profile gets a TC line with its KOfam threshold
### from ko_list, written as v4 does ("TC <thr> <thr>", after CKSUM), so step 2's hmmsearch --cut_tc applies it; a KO
### without a KOfam threshold stops the build. Model names come from the 'name' column (K10944 -> K10944_pmoA, as v4
### already has a K10944). Also writes all_additional_hmms_v5_names.txt (all model names, for step 3) next to this script.
### Usage (Perlmutter): bash build_additional_hmms_v5.sh
set -euo pipefail
HERE=$(dirname "$(realpath "$0")")
V4=/global/homes/u/ukaraoz/m3523/bgbgc_sfa/blodgett/soil_warming_omics/binning/additional_hmms/hmm_select/all_additional_hmms_v4.hmm
KOFAM=/global/cfs/cdirs/m4915/ref_data/kegg/kofamscan_052026      # KOfam May 2026: ko_list, profiles/
OUT=/global/cfs/cdirs/m4915/ref_data/additional_hmms
HMMPRESS=${HMMPRESS:-/global/homes/u/ukaraoz/bin/hmmpress}          # HMMER 3.2, as step 2's hmmsearch
mkdir -p "$OUT"; V5="$OUT/all_additional_hmms_v5.hmm"; tmp="$V5.tmp"
cp "$V4" "$tmp"
tail -n +2 "$HERE/additional_hmms_v5_added.tsv" | while IFS=$'\t' read -r ko name tier gene; do
  thr=$(awk -F'\t' -v k="$ko" '$1 == k {print $2}' "$KOFAM/ko_list")
  case "$thr" in ""|-) echo "error: no KOfam threshold for $ko" >&2; exit 1;; esac
  awk -v n="$name" -v t="$thr" '/^NAME / {print "NAME  " n; next} {print} /^CKSUM / {printf "TC    %s %s\n", t, t}' \
    "$KOFAM/profiles/$ko.hmm" >> "$tmp"
  echo "$ko -> $name  TC $thr"
done
grep '^NAME' "$tmp" | awk '{print $2}' > "$HERE/all_additional_hmms_v5_names.txt"
dup=$(sort "$HERE/all_additional_hmms_v5_names.txt" | uniq -d)
[ -z "$dup" ] || { echo "error: duplicate model names: $dup" >&2; exit 1; }
n_tc=$(grep -c '^TC ' "$tmp"); n=$(wc -l < "$HERE/all_additional_hmms_v5_names.txt")
[ "$n_tc" -eq "$n" ] || { echo "error: $n models but $n_tc TC lines" >&2; exit 1; }
mv "$tmp" "$V5"; rm -f "$V5".h3?
"$HMMPRESS" "$V5" > /dev/null
echo "$n models (all with TC) in $V5"
