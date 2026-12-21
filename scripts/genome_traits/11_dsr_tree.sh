#!/bin/bash
### Step 11: place NEON DsrA and DsrB on reference trees of typed sequences (step 10) to tell oxidative (reverse Dsr,
### sulfur oxidizers) from reductive DsrAB (sulfate/sulfite reducers, disproportionators).
###   input   reference/dsr_refs/ (step 10), <microtrait.tables_dir>/hmm_matrix.txt (which genomes have dsrA/dsrB),
###           <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1), microtrait dsrA/dsrB HMMs, KOfam marker profiles
###   output  <work_dir>/genomes.tsv               genomes with a microtrait dsrA or dsrB hit
###           <work_dir>/query_{A,B}.faa, query_meta.tsv   their DsrA/DsrB (best of dsrA/dsrB HMMs, trusted cutoffs)
###           <work_dir>/<A|B>/                    reference tree (IQ-TREE), EPA-ng placements, gappa assignments, and a
###                                                FastTree tree of references + queries (full.treefile, figures only)
###           <work_dir>/neighborhood.tsv          per protein: Dsr pathway genes within dsr_tree.neighbor_window
###                                                (dsrD, dsrE/F/H [TusD/C/B-like], dsrC, dsrMKJOP, dsrL); contig_edge
###           <work_dir>/dsr_placements.tsv        per protein: type (oxidative/reductive/reductive_archaeal) and lineage
###                                                with aLWR; call = type if aLWR >= min_alwr, else unresolved
###           <work_dir>/dsr_genome_calls.tsv      per genome: oxidative / reductive / mixed / unresolved, basis (DsrA if
###                                                placed, else DsrB), aLWR, placements, supporting genes nearby
### Method as steps 7 and 9: MAFFT L-INS-i, trimAl -gappyout, IQ-TREE ModelFinder + 1000 UFBoot / SH-aLRT, rooted on the
### reductive archaeal type (Thermoproteaceae); RAxML-NG --evaluate for EPA-ng's model; mafft --add --keeplength; EPA-ng;
### gappa examine assign.
### Usage (Perlmutter, inside an allocation): bash 11_dsr_tree.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
cfg() { python "$HERE/dsr.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg dsr_tree.refs_dir); WORK=$(cfg dsr_tree.work_dir); T=$(cfg dsr_tree.threads)
FAA_DIR=$(cfg microtrait.per_genome_dir); MT=$(cfg dsr_tree.microtrait_hmm_file)
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
FT=$(command -v FastTree || command -v fasttree || echo "$HOME/bin/FastTree")
[ -s "$REFS/dsr_refs_A.faa" ] || { echo "missing $REFS/dsr_refs_A.faa: run step 10"; exit 1; }
mkdir -p "$WORK"; cd "$WORK"
echo "$(date) work $WORK, $(basename "$IQ")"

# 1. genomes with dsrA/dsrB, their proteins, DsrA and DsrB among them
python "$HERE/dsr.py" genomes "$CONFIG" genomes.tsv
awk -F'\t' 'NR > 1 {print $1}' genomes.tsv | while read -r id; do
  f="$FAA_DIR/$id.prodigal.faa"; [ -s "$f" ] || { echo "warning: no proteins for $id" >&2; continue; }
  sid=$(echo "$id" | sed 's/[^A-Za-z0-9._-]/_/g')
  awk -v p="Q__${sid}__" '/^>/ {id = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", id); print ">" p id; next} {print}' "$f"
done | awk -f "$HERE/drop_long.awk" > query_proteins.faa
cfg dsr_tree.models | tr ' ' '\n' > dsr.models
hmmfetch -f "$MT" dsr.models > dsr.hmm
hmmsearch --cpu "$T" --cut_tc --noali --domtblout query.domtblout dsr.hmm query_proteins.faa > /dev/null
python "$HERE/dsr.py" extract "$CONFIG" query.domtblout query_proteins.faa genomes.tsv .

# 1b. gene neighbourhood: Dsr pathway genes near each DsrA/DsrB
python "$HERE/dsr.py" neighbors "$CONFIG" query_proteins.faa query_meta.tsv .
cfg dsr_tree.marker_mt | tr ' ' '\n' > markers_mt.models
hmmfetch -f "$MT" markers_mt.models > markers_mt.hmm
hmmsearch --cpu "$T" --cut_tc --noali --domtblout markers_mt.domtblout markers_mt.hmm neighbors.faa > /dev/null
KD=$(cfg dsr_tree.kofam_profiles_dir)
for k in $(cfg dsr_tree.marker_ko_list); do cat "$KD/$k.hmm"; done > markers_ko.hmm
hmmsearch --cpu "$T" --noali --domtblout markers_ko.domtblout markers_ko.hmm neighbors.faa > /dev/null
python "$HERE/dsr.py" neighborhood "$CONFIG" markers_mt.domtblout markers_ko.domtblout .

# 2. per subunit: reference tree, placement, assignment
for s in A B; do
  mkdir -p "$s"; ( cd "$s"
  [ -s "../query_$s.faa" ] || { echo "subunit $s: no queries"; exit 0; }
  cp "$REFS/dsr_refs_${s}_taxon.tsv" taxon.tsv
  OUT=$(awk -F'\t' '$2 ~ /;reductive_archaeal;/ {printf "%s%s", (n++ ? "," : ""), $1}' taxon.tsv)
  echo "$(date) subunit $s: $(grep -c '>' "$REFS/dsr_refs_$s.faa") references, $(grep -c '>' "../query_$s.faa") queries"
  mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/dsr_refs_$s.faa" > ref.aln
  trimal -in ref.aln -out ref.trim.aln -gappyout -colnumbering > ref.cols
  "$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -alrt 1000 -T "$T" --prefix ref ${OUT:+-o "$OUT"} -redo -quiet
  MODEL=$(python "$HERE/dsr.py" model ref.iqtree)
  raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null
  mafft --add "../query_$s.faa" --keeplength --thread "$T" --quiet ref.aln > all.aln
  python "$HERE/dsr.py" mask all.aln ref.cols Q__ query.trim.aln
  rm -rf epa; mkdir epa
  epa-ng --ref-msa ref.trim.aln --tree ref.eval.raxml.bestTree --query query.trim.aln \
         --model ref.eval.raxml.bestModel --outdir epa --threads "$T" --redo > epa.log
  gappa examine assign --jplace-path epa/epa_result.jplace --taxon-file taxon.tsv --per-query-results \
        --out-dir assign --allow-file-overwriting > assign.log
  cat ref.trim.aln query.trim.aln > full.trim.aln
  "$FT" -lg -quiet full.trim.aln > full.treefile 2> fasttree.log || "$FT" -quiet full.trim.aln > full.treefile 2>> fasttree.log )
done

# 3. per-protein placements and per-genome calls
python "$HERE/dsr.py" summarize "$CONFIG" .
echo "$(date) done"
