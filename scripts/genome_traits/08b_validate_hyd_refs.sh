#!/bin/bash
### Step 8b: validate the [NiFe] reference set (step 8) before using it in step 9.
###   1. reference tree as in step 9 (MAFFT L-INS-i, trimAl -gappyout, IQ-TREE ModelFinder + UFBoot, rooted on the root_groups (default groups 3/4);
###      RAxML-NG --evaluate for the EPA-ng model)
###   2. leave-one-out: every reference is pruned from the tree (ape::drop.tip; remaining branch lengths kept) and from
###      the alignment and taxon file, then placed back with EPA-ng and assigned with gappa; result per reference:
###      ok (own subgroup, aLWR >= min_alwr), wrong (another subgroup, aLWR >= min_alwr), weak_own / weak_other
###   3. clade check: for each subgroup, the clade of its references' MRCA and which other subgroups fall inside
###   output  <refs_dir>/validation/hyd_refs_loo.tsv, hyd_refs_clades.tsv (+ the tree files used)
### References that fail are dropped (or relabelled) in reference/hyd_refs/hyd_refs_curation.tsv with the reason;
### make_hyd_refs.R carries the status and reason into hyd_refs.tsv; then rerun step 8 and this check.
### Usage (Perlmutter, inside an allocation): bash 08b_validate_hyd_refs.sh <config.yaml>
# conda's (de)activate scripts reference unset variables, so activate before set -u
source ~/bin/miniconda3/etc/profile.d/conda.sh; conda activate "${CUMMO_ENV:-cummo}"
set -euo pipefail
CONFIG=$(realpath "$1"); HERE=$(dirname "$(realpath "$0")")
export HYD_SECTION=${HYD_SECTION:-hyd_tree}   # config section (hyd4_tree: group 4 tree)
cfg() { python "$HERE/hyd.py" cfg "$CONFIG" "$1"; }
REFS=$(cfg $HYD_SECTION.refs_dir); T=$(cfg $HYD_SECTION.threads); MINLWR=$(cfg $HYD_SECTION.min_alwr)
RSCRIPT=${HYD_RSCRIPT:-$HOME/bin/miniconda3/envs/R/bin/Rscript}   # R with ape
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
V="$REFS/validation"; mkdir -p "$V"; cd "$V"
echo "$(date) $(grep -c '>' "$REFS/hyd_refs.faa") references -> $V"

# 1. reference tree
cp "$REFS/hyd_refs_taxon.tsv" taxon.tsv
ROOTG=$(cfg $HYD_SECTION.root_groups); ROOTG=${ROOTG:-3 4}   # outgroup: reference groups (column 5 of hyd_refs_meta.tsv)
OUT=$(awk -F'\t' -v g=" $ROOTG " 'NR > 1 && index(g, " " $5 " ") {printf "%s%s", (n++ ? "," : ""), $1}' "$REFS/hyd_refs_meta.tsv")
mafft --localpair --maxiterate 1000 --thread "$T" --quiet "$REFS/hyd_refs.faa" > ref.aln
trimal -in ref.aln -out ref.trim.aln -gappyout
"$IQ" -s ref.trim.aln -m MFP -mset LG,WAG,JTT -mrate E,I,G,I+G -B 1000 -T "$T" --prefix ref -o "$OUT" -redo -quiet
MODEL=$(python "$HERE/hyd.py" model ref.iqtree)
raxml-ng --evaluate --msa ref.trim.aln --tree ref.treefile --model "$MODEL" --prefix ref.eval --threads "$T" --redo > /dev/null

# 2. leave-one-out placements
rm -rf loo; python "$HERE/hyd.py" loo_prep ref.trim.aln taxon.tsv loo
"$RSCRIPT" -e 'suppressMessages(library(ape)); tr = read.tree("ref.eval.raxml.bestTree");
  for (l in readLines("loo/labels.txt")) write.tree(drop.tip(tr, l), file.path("loo", paste0(l, ".nwk")))'
export MODELF="$V/ref.eval.raxml.bestModel"
xargs -P "$((T / 2))" -I{} sh -c 'cd loo && mkdir -p "{}" && epa-ng --ref-msa "{}.ref.aln" --tree "{}.nwk" --query "{}.query.aln" \
  --model "$MODELF" --outdir "{}" --threads 2 --redo > "{}/epa.log" 2>&1 && gappa examine assign --jplace-path "{}/epa_result.jplace" \
  --taxon-file "{}.taxon.tsv" --per-query-results --out-dir "{}" --allow-file-overwriting > "{}/assign.log" 2>&1 || echo "failed {}"' \
  < loo/labels.txt
python "$HERE/hyd.py" loo_summary loo taxon.tsv "$MINLWR" hyd_refs_loo.tsv

# 3. clade check per subgroup (rooted reference tree)
OUTG="$OUT" "$RSCRIPT" -e 'suppressMessages(library(ape)); tr = read.tree("ref.treefile"); tx = read.delim("taxon.tsv", header = FALSE)
  sg = setNames(sub(".*;", "", tx$V2), tx$V1); og = strsplit(Sys.getenv("OUTG"), ",")[[1]]
  tr = root(tr, outgroup = intersect(og, tr$tip.label), resolve.root = TRUE); out = NULL
  for (s in sort(unique(sg))) { tl = intersect(names(sg)[sg == s], tr$tip.label); if (length(tl) < 2) next
    d = extract.clade(tr, getMRCA(tr, tl))$tip.label; o = setdiff(d, tl)
    tb = sort(table(sg[o]), decreasing = TRUE); intr = if (length(o)) paste(names(tb), tb, sep = ":", collapse = " ") else ""
    out = rbind(out, data.frame(subgroup = s, n_refs = length(tl), clade_tips = length(d), clean = length(o) == 0,
                                intruders = intr)) }
  write.table(out, "hyd_refs_clades.tsv", sep = "\t", quote = FALSE, row.names = FALSE)'
cat hyd_refs_clades.tsv
echo "$(date) done"
