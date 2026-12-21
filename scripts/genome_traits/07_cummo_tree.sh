#!/bin/bash
### Step 7: place NEON CuMMO proteins (pmoA/amoA, B, C) on reference trees built from step 6's reference set.
###   input   reference/cummo_refs/ (step 6), <trait_matrix.out_dir>/pmoA_tree_targets.txt and bin2amopmo.txt (step 5),
###           <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1)
###   output  <work_dir>/genomes.tsv               tree targets + controls (called candidates, <= controls_per_family each)
###           <work_dir>/<A|B|C>/                  ref alignment, reference tree (IQ-TREE), EPA-ng placements, gappa
###                                                assignments, and a de novo tree of references + queries (full.treefile)
###           <work_dir>/cummo_placements.tsv      per protein: group/clade and its accumulated likelihood weight (aLWR)
###           <work_dir>/cummo_genome_calls.tsv    per genome: placements per subunit, call (PMO/AMO/neither/unresolved)
### Per subunit: MAFFT L-INS-i of the references, trimAl -gappyout, IQ-TREE ModelFinder (models RAxML-NG/EPA-ng support)
### with 1000 UFBoot + SH-aLRT, rooted on archaeal AmoA (OUTGROUP); RAxML-NG --evaluate for EPA-ng's model; queries
### added with mafft --add --keeplength and cut to the trimAl columns; EPA-ng placement; gappa examine assign.
### Usage (Perlmutter, inside an allocation): bash 07_cummo_tree.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
cfg() { python "$HERE/cummo.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg cummo_tree.refs_dir); WORK=$(cfg cummo_tree.work_dir); T=$(cfg cummo_tree.threads)
FAA_DIR=$(cfg microtrait.per_genome_dir)
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
mkdir -p "$WORK"; cd "$WORK"
for s in A B C; do [ -s "$REFS/cummo_refs_$s.faa" ] || { echo "missing $REFS/cummo_refs_$s.faa: run step 6"; exit 1; }; done
echo "$(date) work $WORK, $(basename "$IQ")"

# 1. genomes and their CuMMO proteins (same HMMs and cutoffs as the references)
python "$HERE/cummo.py" select "$CONFIG" genomes.tsv
awk -F'\t' 'NR > 1 {print $1}' genomes.tsv | while read -r id; do
  f="$FAA_DIR/$id.prodigal.faa"; [ -s "$f" ] || { echo "warning: no proteins for $id" >&2; continue; }
  sid=$(echo "$id" | sed 's/[^A-Za-z0-9._-]/_/g')
  awk -v p="Q__${sid}__" '/^>/ {id = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", id); print ">" p id; next} {print}' "$f"
done | awk -f "$HERE/drop_long.awk" > query_proteins.faa
hmmsearch --cpu "$T" -E 1e-5 --noali --domtblout query.domtblout "$REFS/cummo.hmm" query_proteins.faa > /dev/null
python "$HERE/cummo.py" extract "$CONFIG" query.domtblout query
python "$HERE/cummo.py" queryset "$CONFIG" query.hits.tsv query_proteins.faa genomes.tsv .

# 2. per subunit: reference tree, placement, assignment
for s in A B C; do
  [ -s "query_$s.faa" ] || { echo "subunit $s: no query proteins"; continue; }
  mkdir -p "$s"; cd "$s"
  awk -F'\t' -v s="$s" '$2 == s {print $1 "\t" $8}' "$REFS/cummo_refs_meta.tsv" > taxon.tsv
  OUT=$(awk -F'\t' -v s="$s" '$2 == s && $6 == "OUTGROUP" {printf "%s%s", (n++ ? "," : ""), $1}' "$REFS/cummo_refs_meta.tsv")
  ROOT=${OUT:+-o $OUT}
  echo "$(date) subunit $s: $(grep -c '>' "$REFS/cummo_refs_$s.faa") references, $(grep -c '>' ../query_$s.faa) queries"
  mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/cummo_refs_$s.faa" > ref.aln
  trimal -in ref.aln -out ref.trim.aln -gappyout -colnumbering > ref.cols
  "$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -alrt 1000 -T "$T" --prefix ref $ROOT -redo -quiet
  MODEL=$(python "$HERE/cummo.py" model ref.iqtree)
  raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null
  mafft --add "../query_$s.faa" --keeplength --thread "$T" --quiet ref.aln > all.aln
  python "$HERE/cummo.py" mask all.aln ref.cols Q__ query.trim.aln
  rm -rf epa; mkdir epa
  epa-ng --ref-msa ref.trim.aln --tree ref.eval.raxml.bestTree --query query.trim.aln \
         --model ref.eval.raxml.bestModel --outdir epa --threads "$T" --redo > epa.log
  gappa examine assign --jplace-path epa/epa_result.jplace --taxon-file taxon.tsv --per-query-results \
        --out-dir assign --allow-file-overwriting > assign.log
  # de novo tree of references + queries, for inspection and figures
  cat ref.trim.aln query.trim.aln > full.trim.aln
  "$IQ" -s full.trim.aln -m "$(grep -oP 'Best-fit model according to \w+: \K\S+' ref.iqtree)" -B 1000 -T "$T" \
        --prefix full $ROOT -redo -quiet
  cd ..
done

# 3. per-protein placements and per-genome calls
python "$HERE/cummo.py" summarize "$CONFIG" .
echo "$(date) done"
