#!/bin/bash
### Step 15: place NEON NxrA/NarG-family proteins on the reference tree of step 14 to tell nitrite oxidoreductase
### (NXR: Nitrospira incl. comammox, Nitrospina, Nitrotoga, Nitrobacter, Nitrococcus, Nitrolancea) from NarG, anammox
### NXR and other DMSO reductase family members.
###   input   reference/nxr_refs/ (step 14), step 2 domtblouts (models nxr_tree.models), <id>.prodigal.faa (step 1)
###   output  <work_dir>/query.faa, query_meta.tsv   proteins hitting the models (trusted cutoffs; HMM cov >= min_hmm_cov)
###           <work_dir>/ref.*, epa/, assign/       reference tree (IQ-TREE), EPA-ng placements, gappa assignments
###           <work_dir>/full.treefile              FastTree tree of references + queries (figures only)
###           <work_dir>/nxr_placements.tsv         per protein: group, clade, aLWR, call (group if aLWR >= min_alwr)
###           <work_dir>/nxr_genome_calls.tsv       per genome: nxr (1 if a protein is placed in an NXR group), clades
### Method as steps 7, 9, 11: MAFFT L-INS-i, trimAl -gappyout, IQ-TREE ModelFinder + 1000 UFBoot / SH-aLRT, rooted on
### NapA/DmsA; RAxML-NG --evaluate; mafft --add --keeplength; EPA-ng; gappa examine assign.
### Usage (Perlmutter): bash 15_nxr_tree.sh <config.yaml>
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
cfg() { python "$HERE/nxr.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg nxr_tree.refs_dir); WORK=$(cfg nxr_tree.work_dir); T=$(cfg nxr_tree.threads)
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
FT=$(command -v FastTree || command -v fasttree || echo "$HOME/bin/FastTree")
[ -s "$REFS/nxr_refs.faa" ] || { echo "missing $REFS/nxr_refs.faa: run step 14"; exit 1; }
mkdir -p "$WORK"; cd "$WORK"; echo "$(date) work $WORK"
python "$HERE/nxr.py" queries "$CONFIG" .
cp "$REFS/nxr_refs_taxon.tsv" taxon.tsv
OUT=$(awk -F'\t' '$2 ~ /;outgroup;/ {printf "%s%s", (n++ ? "," : ""), $1}' taxon.tsv)
mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/nxr_refs.faa" > ref.aln
trimal -in ref.aln -out ref.trim.aln -gappyout -colnumbering > ref.cols
"$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -alrt 1000 -T "$T" --prefix ref -o "$OUT" -redo -quiet
MODEL=$(python "$HERE/nxr.py" model ref.iqtree)
raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null
mafft --add query.faa --keeplength --thread "$T" --quiet ref.aln > all.aln
python "$HERE/nxr.py" mask all.aln ref.cols Q__ query.trim.aln
rm -rf epa; mkdir epa
epa-ng --ref-msa ref.trim.aln --tree ref.eval.raxml.bestTree --query query.trim.aln \
       --model ref.eval.raxml.bestModel --outdir epa --threads "$T" --redo > epa.log
gappa examine assign --jplace-path epa/epa_result.jplace --taxon-file taxon.tsv --per-query-results \
      --out-dir assign --allow-file-overwriting > assign.log
cat ref.trim.aln query.trim.aln > full.trim.aln
"$FT" -lg -quiet full.trim.aln > full.treefile 2> fasttree.log
python "$HERE/nxr.py" summarize "$CONFIG" .
echo "$(date) done"
