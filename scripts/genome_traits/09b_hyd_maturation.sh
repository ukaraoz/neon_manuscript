#!/bin/bash
### Step 9b: [NiFe] maturation genes (HypA-F) anywhere in each genome placed on a hydrogenase tree (run by
### 09_hyd_tree.sh after the placements; can be rerun alone). Config section from HYD_SECTION (default hyd_tree);
### does nothing unless <section>.maturation_ko_list is set. KOfam profiles (<section>.kofam_profiles_dir) at their
### KEGG thresholds (<section>.kofam_ko_list: full-sequence or domain score, column 3).
### Input: <work_dir>/hyd_genome_calls.tsv, microtrait per-genome proteins. Output: <work_dir>/hyd_maturation.tsv
### (genome, n_maturation, maturation_kos), used by step 4 (hyd4_h2) for the group 4 H2 evolution call.
### Usage (Perlmutter): HYD_SECTION=hyd4_tree bash 09b_hyd_maturation.sh <config.yaml>
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
export HYD_SECTION=${HYD_SECTION:-hyd_tree}
cfg() { python "$HERE/hyd.py" cfg "$CONFIG" "$1"; }
MK=$(cfg $HYD_SECTION.maturation_ko_list)
[ -z "$MK" ] && exit 0
WORK=$(cfg $HYD_SECTION.work_dir); T=$(cfg $HYD_SECTION.threads); FAA_DIR=$(cfg microtrait.per_genome_dir)
KD=$(cfg $HYD_SECTION.kofam_profiles_dir); KL=$(cfg $HYD_SECTION.kofam_ko_list)
cd "$WORK"
# [NiFe] maturation genes (HypA-F) anywhere in each placed genome, KOfam profiles at
#    their KEGG thresholds (ko_list: full-sequence or domain score) -> hyd_maturation.tsv (genome, n_maturation, kos).
#    Used by step 4 for the group 4 H2 evolution call (an active [NiFe] site needs HypA-F; added 2026-12-18).
for k in $MK; do cat "$KD/$k.hmm"; done > maturation.hmm
awk -F'\t' -v ks=" $MK " 'index(ks, " " $1 " ") {print $1 "\t" $2 "\t" $3}' "$KL" > maturation_thr.tsv
tail -n +2 hyd_genome_calls.tsv | cut -f1 | sort -u > maturation_genomes.txt
while read -r g; do sed "s/^>/>${g}|/" "$FAA_DIR/$g.prodigal.faa"; done < maturation_genomes.txt | awk -f "$HERE/drop_long.awk" > maturation.faa
hmmsearch --cpu "$T" --noali --tblout maturation.tbl maturation.hmm maturation.faa > /dev/null
awk 'NR == FNR {t[$1] = $2; s[$1] = $3; next} !/^#/ {v = (s[$3] == "domain") ? $9 : $6; if (v >= t[$3]) {split($1, a, "|"); print a[1] "\t" $3}}' \
    maturation_thr.tsv maturation.tbl | sort -u > maturation_hits.tsv
awk -F'\t' 'NR == FNR {n[$1]++; k[$1] = k[$1] (k[$1] ? "," : "") $2; next} {print $1 "\t" (n[$1] + 0) "\t" k[$1]}' \
    maturation_hits.tsv maturation_genomes.txt | sort | (printf "genome\tn_maturation\tmaturation_kos\n"; cat) > hyd_maturation.tsv
rm -f maturation.faa
echo "$(date) maturation genes: $(awk -F'\t' 'NR > 1 && $2 >= 4' hyd_maturation.tsv | wc -l) of $(wc -l < maturation_genomes.txt) genomes with >= 4 of $(echo $MK | wc -w)"
