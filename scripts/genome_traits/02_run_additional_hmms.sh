#!/bin/bash
### Step 2: hmmsearch of the additional HMMs (not in microtrait) against each genome's proteins.
### Replaces scripts/bins_run-additional-hmms.sh (which only printed the commands); this one runs them.
### The HMM set: all_additional_hmms_v5.hmm (519 models, all with trusted cutoffs) = v4 (491 models, assembled for the
### soil-warming work from METABOLIC, Dove et al., storage-compound and other models; reference/additional_hmms_info.tsv)
### + 28 KOfam profiles (amoA/pmoA, sMMO and other soluble di-iron monooxygenases; reference/build_additional_hmms_v5.sh,
### reference/additional_hmms_notes.md).
###   input   <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1)
###   output  <additional_hmms.domtblout_dir>/<id><domtblout_suffix>; a genome is skipped if its output is complete
### hmmsearch --cut_tc --noali, <cpu_per_job> threads per genome, <jobs> genomes in parallel per node. The HMM file is
### first copied to node memory (/dev/shm) so the searches do not each re-read it from CFS.
### Several nodes: run one task per node (srun -N <n> --ntasks-per-node=1); task k of n takes every n-th genome
### (SLURM_PROCID, SLURM_NTASKS).
### Usage (Perlmutter, inside an allocation): [srun -N <n> --ntasks-per-node=1] bash 02_run_additional_hmms.sh <config.yaml>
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

# genomes with a .prodigal.faa whose microtrait run has finished (.microtrait.rds written), so a .faa still being
# written by a running step 1 is never searched; rerun after step 1 to pick up the rest
TASK=${SLURM_PROCID:-0}; NTASKS=${SLURM_NTASKS:-1}; IDS="$OUT/.ids.$TASK"
ls "$FAA_DIR" | grep '\.prodigal\.faa$' | sed 's/\.prodigal\.faa$//' | while read -r id; do
  [ -s "$FAA_DIR/$id.microtrait.rds" ] && echo "$id"; done | awk -v k="$TASK" -v n="$NTASKS" '(NR - 1) % n == k' > "$IDS"
n=$(wc -l < "$IDS")
# local copy of the HMM file (a node's tasks share it; removed at exit)
LOCAL=/dev/shm/$(basename "$HMM").$$
cp "$HMM" "$LOCAL"; trap 'rm -f "$LOCAL"' EXIT; HMM=$LOCAL
echo "$(date) $(hostname) task $TASK of $NTASKS: $n genomes, $(grep -c '^NAME' "$HMM") HMMs, $JOBS jobs x $CPU threads -> $OUT"

one() {
  id=$1; out="$OUT/$id$SUFFIX"
  if [ -s "$out" ] && tail -1 "$out" | grep -q '\[ok\]'; then return 0; fi
  "$HMMSEARCH" --domtblout "$out.tmp" --cpu "$CPU" --noali --cut_tc "$HMM" "$FAA_DIR/$id.prodigal.faa" > /dev/null && mv "$out.tmp" "$out"
}
export -f one; export OUT SUFFIX HMMSEARCH CPU HMM FAA_DIR
xargs -P "$JOBS" -I{} bash -c 'one {} || echo "FAILED {}"' < "$IDS"
done_n=$(while read -r id; do tail -1 "$OUT/$id$SUFFIX" 2>/dev/null | grep -q '\[ok\]' && echo; done < "$IDS" | wc -l)
echo "$(date) task $TASK done: $done_n of $n genomes; $(ls "$OUT" | grep -c -- "$SUFFIX\$") outputs in total"
