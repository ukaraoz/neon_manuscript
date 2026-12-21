#!/bin/bash
### Step 10b: validate the DsrA/DsrB reference sets (step 10) before using them in step 11.
###   per subunit (A = DsrA, B = DsrB): reference tree as in step 11 (MAFFT L-INS-i, trimAl -gappyout, IQ-TREE ModelFinder
###   + UFBoot, rooted on the reductive archaeal type; RAxML-NG --evaluate), then leave-one-out: every reference is pruned
###   from the tree (ape::drop.tip) and from the alignment and taxon file, placed back with EPA-ng and assigned with
###   gappa; per reference: ok (own type, aLWR >= min_alwr) / wrong_type / weak_own / weak_other, and lineage_ok
###   output  <refs_dir>/validation/<A|B>/dsr_refs_loo.tsv (+ the tree files used)
### References that fail are dropped from reference/dsr_refs/dsr_refs.tsv with the reason in its note; rerun steps 10, 10b.
### Usage (Perlmutter, inside an allocation): bash 10b_validate_dsr_refs.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
cfg() { python "$HERE/dsr.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg dsr_tree.refs_dir); T=$(cfg dsr_tree.threads); MINLWR=$(cfg dsr_tree.min_alwr)
RSCRIPT=${DSR_RSCRIPT:-$HOME/bin/miniconda3/envs/R/bin/Rscript}   # R with ape
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
for s in A B; do
  V="$REFS/validation/$s"; mkdir -p "$V"; cd "$V"
  echo "$(date) subunit $s: $(grep -c '>' "$REFS/dsr_refs_$s.faa") references -> $V"
  cp "$REFS/dsr_refs_${s}_taxon.tsv" taxon.tsv
  OUT=$(awk -F'\t' '$2 ~ /;reductive_archaeal;/ {printf "%s%s", (n++ ? "," : ""), $1}' taxon.tsv)
  mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/dsr_refs_$s.faa" > ref.aln
  trimal -in ref.aln -out ref.trim.aln -gappyout
  "$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -T "$T" --prefix ref ${OUT:+-o "$OUT"} -redo -quiet
  MODEL=$(python "$HERE/dsr.py" model ref.iqtree)
  raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null
  rm -rf loo; python "$HERE/dsr.py" loo_prep ref.trim.aln taxon.tsv loo
  "$RSCRIPT" -e 'suppressMessages(library(ape)); tr = read.tree("ref.eval.raxml.bestTree");
    for (l in readLines("loo/labels.txt")) write.tree(drop.tip(tr, l), file.path("loo", paste0(l, ".nwk")))'
  export MODELF="$V/ref.eval.raxml.bestModel"
  xargs -P "$((T / 2))" -I{} sh -c 'cd loo && mkdir -p "{}" && epa-ng --ref-msa "{}.ref.aln" --tree "{}.nwk" --query "{}.query.aln" \
    --model "$MODELF" --outdir "{}" --threads 2 --redo > "{}/epa.log" 2>&1 && gappa examine assign --jplace-path "{}/epa_result.jplace" \
    --taxon-file "{}.taxon.tsv" --per-query-results --out-dir "{}" --allow-file-overwriting > "{}/assign.log" 2>&1 || echo "failed {}"' \
    < loo/labels.txt
  python "$HERE/dsr.py" loo_summary loo taxon.tsv "$MINLWR" dsr_refs_loo.tsv
done
echo "$(date) done"
