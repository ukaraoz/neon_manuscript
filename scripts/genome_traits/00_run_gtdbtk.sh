#!/bin/bash
### Step 0: GTDB taxonomy of every genome with GTDB-Tk classify_wf. The result is the taxonomy input of step 4
### (trait_matrix.taxonomy_files).
###
### What classify_wf does
###   1. identify: Prodigal gene calls; finds the 120 bacterial (bac120) and 53 archaeal (ar53) marker genes
###   2. align:    marker alignment; each genome goes to the bacterial or archaeal set by the share of markers found
###   3. classify: skani ANI to GTDB species representatives; a genome within a representative's ANI radius (and
###                alignment fraction >= min_af) takes its species; others are placed in the GTDB reference tree with
###                pplacer and classified by relative evolutionary divergence (RED). Bacteria use the split
###                (class-level) trees unless gtdbtk.full_tree is true.
###
### Config keys (YAML, section gtdbtk; genomes from section genomes)
###   gtdbtk.bin_dir      folder with the gtdbtk executable (its conda env)
###   gtdbtk.data_dir     GTDB-Tk reference data (sets GTDBTK_DATA_PATH); release checked against gtdbtk.release
###   gtdbtk.out_dir      output folder
###   gtdbtk.cpus, gtdbtk.pplacer_cpus, gtdbtk.min_af, gtdbtk.full_tree, gtdbtk.tmp_dir
###
### Outputs (gtdbtk.out_dir)
###   gtdbtk.bac120.summary.tsv, gtdbtk.ar53.summary.tsv   GTDB-Tk's own tables (one row per genome)
###   gtdbtk.ar53bac120.summary.tsv                        both combined (the file step 4 reads)
###   gtdbtk_run_info.txt                                  GTDB-Tk version, release, inputs, parameters, genome counts
###   classify_wf.log                                      GTDB-Tk log
###
### Usage (Perlmutter; ~ 2-6 h for 1,500 genomes on one CPU node; pplacer needs ~ 60-100 GB with split trees)
###   sbatch -A m4915 -q regular -C cpu -N 1 -t 08:00:00 -J gtdbtk --wrap "bash 00_run_gtdbtk.sh <config.yaml>"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
RSCRIPT=${RSCRIPT:-Rscript}
cfg() { $RSCRIPT -e "source('$HERE/lib.R'); c = read_config('$CONFIG'); v = c; for (k in strsplit('$1', '.', fixed = TRUE)[[1]]) v = v[[k]]; cat(if (is.null(v)) '' else as.character(v))" 2>/dev/null; }

FASTA_DIR=$(cfg genomes.fasta_dir); EXT=$(cfg genomes.fasta_ext); IDS=$(cfg genomes.ids_file)
BIN=$(cfg gtdbtk.bin_dir); export GTDBTK_DATA_PATH=$(cfg gtdbtk.data_dir); RELEASE=$(cfg gtdbtk.release)
OUT=$(cfg gtdbtk.out_dir); CPUS=$(cfg gtdbtk.cpus); PCPUS=$(cfg gtdbtk.pplacer_cpus)
MIN_AF=$(cfg gtdbtk.min_af); FULL=$(cfg gtdbtk.full_tree); TMP=$(cfg gtdbtk.tmp_dir)
export PATH=$BIN:$PATH
mkdir -p "$OUT"

# ---- checks: reference data release, input genomes ----
DATA_REL=$(grep -oP '^VERSION_DATA=\K.*' "$GTDBTK_DATA_PATH/metadata/metadata.txt")
[ -z "$RELEASE" ] || [ "$DATA_REL" = "$RELEASE" ] || { echo "data release $DATA_REL != configured $RELEASE"; exit 1; }
# batch file: <fasta path> <genome id>; genome ids = file names without the extension (as in the other steps)
if [ -n "$IDS" ]; then sed "s/${EXT//./\\.}\$//" "$IDS"; else ls "$FASTA_DIR" | grep "${EXT//./\\.}\$" | sed "s/${EXT//./\\.}\$//"; fi \
  | awk -v d="$FASTA_DIR" -v e="$EXT" '{print d "/" $1 e "\t" $1}' > "$OUT/batchfile.tsv"
N=$(wc -l < "$OUT/batchfile.tsv")
echo "$(date) GTDB-Tk $(gtdbtk --version 2>&1 | grep -oP 'version \K\S+'), data $DATA_REL, $N genomes, $CPUS cpus"

# ---- classify_wf ----
ARGS=(--batchfile "$OUT/batchfile.tsv" --out_dir "$OUT" --cpus "$CPUS" --pplacer_cpus "$PCPUS" --min_af "$MIN_AF")
[ "$FULL" = "TRUE" ] && ARGS+=(--full_tree)
[ -n "$TMP" ] && { mkdir -p "$TMP"; ARGS+=(--tmpdir "$TMP"); }
if [ ! -s "$OUT/classify_wf.done" ]; then
  gtdbtk classify_wf "${ARGS[@]}" > "$OUT/classify_wf.log" 2>&1
  date > "$OUT/classify_wf.done"
fi

# ---- combine bacterial and archaeal summaries (header once) ----
S="$OUT/gtdbtk.ar53bac120.summary.tsv"
FILES=$(ls "$OUT"/gtdbtk.bac120.summary.tsv "$OUT"/gtdbtk.ar53.summary.tsv 2>/dev/null || true)
awk 'FNR == 1 && NR != 1 {next} {print}' $FILES > "$S"
NB=$( [ -s "$OUT/gtdbtk.bac120.summary.tsv" ] && tail -n +2 "$OUT/gtdbtk.bac120.summary.tsv" | wc -l || echo 0)
NA=$( [ -s "$OUT/gtdbtk.ar53.summary.tsv" ] && tail -n +2 "$OUT/gtdbtk.ar53.summary.tsv" | wc -l || echo 0)
NC=$(tail -n +2 "$S" | wc -l)
UNC=$(tail -n +2 "$S" | awk -F'\t' '$2 ~ /^Unclassified/' | wc -l)

{ echo "date	$(date)"; echo "gtdbtk	$(gtdbtk --version 2>&1 | grep -oP 'version \K\S+')"; echo "data	$GTDBTK_DATA_PATH ($DATA_REL)"
  echo "config	$CONFIG"; echo "genomes_in	$N"; echo "bacteria	$NB"; echo "archaea	$NA"; echo "classified_rows	$NC"
  echo "unclassified	$UNC"; echo "min_af	$MIN_AF"; echo "full_tree	$FULL"; } > "$OUT/gtdbtk_run_info.txt"
cat "$OUT/gtdbtk_run_info.txt"
[ "$NC" -eq "$N" ] || echo "WARNING: $((N - NC)) genomes missing from the summary (see gtdbtk.warnings.log / gtdbtk.filtered.tsv)"
