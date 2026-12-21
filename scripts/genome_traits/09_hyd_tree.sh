#!/bin/bash
### Step 9: place NEON [NiFe]-hydrogenase large subunits (HMMs nife-group-1 and nife-group-2ade) on a reference tree
### of subgroup-labelled sequences (step 8) to resolve group 1 subgroups, above all 1h (high-affinity, atmospheric H2).
###   input   reference/hyd_refs/ (step 8), additional_hmms.out_file (step 3, which genomes have a hit),
###           additional_hmms.hmm_file (the [NiFe] HMMs), <microtrait.per_genome_dir>/<id>.prodigal.faa (step 1)
###   output  <work_dir>/genomes.tsv            genomes with a group 1 or 2a/2d/2e hit
###           <work_dir>/query.faa, query_meta.tsv   their [NiFe] large subunits whose best [NiFe] model (all 7 compete,
###                                             trusted cutoffs) is group 1 or 2a/2d/2e, HMM coverage >= min_hmm_cov
###           <work_dir>/ref.*, epa/, assign/   reference tree (IQ-TREE), EPA-ng placements, gappa assignments
###           <work_dir>/full.treefile          FastTree tree of references + queries (inspection and figures only)
###           <work_dir>/neighborhood.tsv       per protein: b-type cytochrome (HyaC/HoxZ, KOfam K03620) and small subunit
###                                             (K06282, K05927) within hyd_tree.neighbor_window genes; contig_edge
###           <work_dir>/hyd_placements.tsv     per protein: group and subgroup with accumulated likelihood weight (aLWR);
###                                             tree_call = subgroup if aLWR >= min_alwr, else group, else unresolved;
###                                             second line: a 1d call needs a neighbouring cytochrome b (else, unless
###                                             at a contig edge, call = group 1 with subgroup unresolved)
###           <work_dir>/hyd_genome_calls.tsv   per genome: subgroups called (after the second line), tree_subgroups,
###                                             second_line, has_1h, has_1d, has_2a, has_anaerobic_1 (1a/1b/1c/1e/1i/1j/1k),
###                                             oxygen_flag (anaerobic subgroup in an order of obligate aerobes; flag only)
### Method as step 7: MAFFT L-INS-i of the references, trimAl -gappyout, IQ-TREE ModelFinder with 1000 UFBoot +
### SH-aLRT, rooted on the group 3 and 4 large subunits; RAxML-NG --evaluate for EPA-ng's model; queries added with
### mafft --add --keeplength and cut to the trimAl columns; EPA-ng; gappa examine assign.
### HYD_REUSE_QUERIES=1 reuses query_proteins.faa, query.faa and query_meta.tsv of a previous run (references changed only).
### Optional maturation_ko_list (+ kofam_ko_list): HypA-F counts per placed genome -> hyd_maturation.tsv (step 4 group 4
### H2 evolution call).
### Usage (Perlmutter, inside an allocation): [HYD_REUSE_QUERIES=1] bash 09_hyd_tree.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
export HYD_SECTION=${HYD_SECTION:-hyd_tree}   # config section (hyd4_tree: group 4 tree)
cfg() { python "$HERE/hyd.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg $HYD_SECTION.refs_dir); WORK=$(cfg $HYD_SECTION.work_dir); T=$(cfg $HYD_SECTION.threads)
FAA_DIR=$(cfg microtrait.per_genome_dir); HMM=$(cfg additional_hmms.hmm_file); MODELS=$(cfg $HYD_SECTION.nife_models)
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
FT=$(command -v FastTree || command -v fasttree || echo "$HOME/bin/FastTree")
[ -s "$REFS/hyd_refs.faa" ] || { echo "missing $REFS/hyd_refs.faa: run step 8"; exit 1; }
mkdir -p "$WORK"; cd "$WORK"
echo "$(date) work $WORK, $(basename "$IQ")"

# 1. genomes with a group 1 / 2a-d-e hit, their proteins, and the [NiFe] large subunits among them
if [ "${HYD_REUSE_QUERIES:-0}" = 1 ] && [ -s query.faa ] && [ -s query_proteins.faa ]; then
  echo "reusing query proteins: $(grep -c '>' query.faa)"
else
python "$HERE/hyd.py" genomes "$CONFIG" genomes.tsv
awk -F'\t' 'NR > 1 {print $1}' genomes.tsv | while read -r id; do
  f="$FAA_DIR/$id.prodigal.faa"; [ -s "$f" ] || { echo "warning: no proteins for $id" >&2; continue; }
  sid=$(echo "$id" | sed 's/[^A-Za-z0-9._-]/_/g')
  awk -v p="Q__${sid}__" '/^>/ {id = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", id); print ">" p id; next} {print}' "$f"
done | awk -f "$HERE/drop_long.awk" > query_proteins.faa
echo "$MODELS" | tr ' ' '\n' > nife.models
hmmfetch -f "$HMM" nife.models > nife.hmm
hmmsearch --cpu "$T" --cut_tc --noali --domtblout query.domtblout nife.hmm query_proteins.faa > /dev/null
python "$HERE/hyd.py" extract "$CONFIG" query.domtblout query_proteins.faa genomes.tsv .
fi

# 1b. gene neighbourhood: cytochrome b and small-subunit genes near each large subunit (KOfam models and thresholds)
python "$HERE/hyd.py" neighbors "$CONFIG" query_proteins.faa query_meta.tsv .
KD=$(cfg $HYD_SECTION.kofam_profiles_dir); MK=$(cfg $HYD_SECTION.marker_ko_list)
if [ -n "$MK" ]; then   # (no markers configured: neighbourhood check skipped)
for k in $MK; do cat "$KD/$k.hmm"; done > markers.hmm
hmmsearch --cpu "$T" --noali --domtblout markers.domtblout markers.hmm neighbors.faa > /dev/null
python "$HERE/hyd.py" neighborhood "$CONFIG" markers.domtblout .
fi

# 2. reference tree, placement, assignment
cp "$REFS/hyd_refs_taxon.tsv" taxon.tsv
ROOTG=$(cfg $HYD_SECTION.root_groups); ROOTG=${ROOTG:-3 4}   # outgroup: reference groups (column 5 of hyd_refs_meta.tsv)
OUT=$(awk -F'\t' -v g=" $ROOTG " 'NR > 1 && index(g, " " $5 " ") {printf "%s%s", (n++ ? "," : ""), $1}' "$REFS/hyd_refs_meta.tsv")
echo "$(date) $(grep -c '>' "$REFS/hyd_refs.faa") references, $(grep -c '>' query.faa) queries; root: groups $ROOTG"
mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/hyd_refs.faa" > ref.aln
trimal -in ref.aln -out ref.trim.aln -gappyout -colnumbering > ref.cols
"$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -alrt 1000 -T "$T" --prefix ref -o "$OUT" -redo -quiet
MODEL=$(python "$HERE/hyd.py" model ref.iqtree)
raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null
mafft --add query.faa --keeplength --thread "$T" --quiet ref.aln > all.aln
python "$HERE/hyd.py" mask all.aln ref.cols Q__ query.trim.aln
rm -rf epa; mkdir epa
epa-ng --ref-msa ref.trim.aln --tree ref.eval.raxml.bestTree --query query.trim.aln \
       --model ref.eval.raxml.bestModel --outdir epa --threads "$T" --redo > epa.log
gappa examine assign --jplace-path epa/epa_result.jplace --taxon-file taxon.tsv --per-query-results \
      --out-dir assign --allow-file-overwriting > assign.log
# tree of references + queries for inspection and figures (FastTree: ~1,400 sequences)
cat ref.trim.aln query.trim.aln > full.trim.aln
# (FastTree -lg can abort on a numerical assertion; the default JTT model is used then)
"$FT" -lg -quiet full.trim.aln > full.treefile 2> fasttree.log || "$FT" -quiet full.trim.aln > full.treefile 2>> fasttree.log

# 3. per-protein placements and per-genome calls
python "$HERE/hyd.py" summarize "$CONFIG" .

# 4. optional (maturation_ko_list): HypA-F genes per placed genome -> hyd_maturation.tsv (09b_hyd_maturation.sh)
bash "$HERE/09b_hyd_maturation.sh" "$CONFIG"
echo "$(date) done"
