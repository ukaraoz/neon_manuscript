#!/bin/bash
### Step 2: hmmsearch of the additional HMMs (not in microtrait) against each genome's proteins.
### Replaces scripts/bins_run-additional-hmms.sh (which only printed the commands); this one runs them.
### The HMM set (all_additional_hmms_v4.hmm, 491 models, all with trusted cutoffs) was assembled for the soil-warming
### work from METABOLIC, Dove et al., storage-compound and other models; see reference/additional_hmms_info.tsv.
###   input   <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1)
###   output  <additional_hmms.domtblout_dir>/<id><domtblout_suffix>; a genome is skipped if its output is complete
### hmmsearch --cut_tc --noali, <cpu_per_job> threads per genome, <jobs> genomes in parallel.
### Usage (Perlmutter, inside an allocation): bash 02_run_additional_hmms.sh <config.yaml>
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
RSCRIPT=${RSCRIPT:-Rscript}
# read values from the YAML config (paths resolved as in lib.R)
cfg() { $RSCRIPT -e "source('$HERE/lib.R'); c = read_config('$CONFIG'); v = c; for (k in strsplit('$1', '.', fixed = TRUE)[[1]]) v = v[[k]]; cat(if (is.null(v)) '' else v)" 2>/dev/null; }

FAA_DIR=$(cfg microtrait.per_genome_dir)
HMM=$(cfg additional_hmms.hmm_file)
OUT=$(cfg additional_hmms.domtblout_dir)
SUFFIX=$(cfg additional_hmms.domtblout_suffix)
HMMSEARCH=$(cfg additional_hmms.hmmsearch); HMMSEARCH=${HMMSEARCH:-hmmsearch}
CPU=$(cfg additional_hmms.cpu_per_job); JOBS=$(cfg additional_hmms.jobs)
[ -s "$HMM" ] || { echo "HMM file not found: $HMM"; exit 1; }
mkdir -p "$OUT"

ls "$FAA_DIR" | grep '\.prodigal\.faa$' | sed 's/\.prodigal\.faa$//' > "$OUT/.ids"
n=$(wc -l < "$OUT/.ids")
echo "$(date) $n genomes, $(grep -c '^NAME' "$HMM") HMMs, $JOBS jobs x $CPU threads -> $OUT"

one() {
  id=$1; out="$OUT/$id$SUFFIX"
  if [ -s "$out" ] && tail -1 "$out" | grep -q '\[ok\]'; then return 0; fi
  "$HMMSEARCH" --domtblout "$out.tmp" --cpu "$CPU" --noali --cut_tc "$HMM" "$FAA_DIR/$id.prodigal.faa" > /dev/null && mv "$out.tmp" "$out"
}
export -f one; export OUT SUFFIX HMMSEARCH CPU HMM FAA_DIR
xargs -P "$JOBS" -I{} bash -c 'one {} || echo "FAILED {}"' < "$OUT/.ids"
echo "$(date) done: $(ls "$OUT" | grep -c -- "$SUFFIX\$") of $n genomes"
