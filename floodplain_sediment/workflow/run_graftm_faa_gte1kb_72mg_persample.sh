#!/bin/bash
### rpsC GraftM on the 72 floodplain metagenomes (IMG proteins on scaffolds >= 1 kb), one graftM run per sample,
### NPAR samples in parallel with NT threads each. A sample is skipped if its output already has a read_tax table,
### so the script can be re-run after an interruption. Then merges the per-sample tables.
### (A single graftM run over all 72 timed out in its combined pplacer step.)
set -euo pipefail
unset PERL5LIB PERL_LOCAL_LIB_ROOT PERL_MB_OPT PERL_MM_OPT
F=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data
export GPKG=$F/rpsC_graftm_pkg/rpsC.GTDB_r232.cap2.gpkg
A=$F/assemblies/faa_gte1kb
export O=$F/rpsC_graftm_runs/faa_gte1kb_72mg_persample
export NT=${NT:-8}; NPAR=${NPAR:-16}
export PATH=/global/homes/u/ukaraoz/bin/miniconda3/envs/graftm/bin:$PATH
mkdir -p $O/logs
files=( $A/*.a.gte1kb.faa ); [ ${#files[@]} -eq 72 ] || { echo "ABORT expected 72 files, found ${#files[@]}"; exit 1; }
echo "start $(date) on $(hostname) | ${#files[@]} samples, $NPAR in parallel x $NT threads"
one() {
  f=$1; s=$(basename $f .a.gte1kb.faa); d=$O/$s
  if ls $d/*/*_read_tax.tsv >/dev/null 2>&1; then echo "skip $s"; return 0; fi
  rm -rf $d
  t0=$(date +%s)
  if graftM graft --forward $f --input_sequence_type aminoacid --graftm_package $GPKG --threads $NT \
       --output_directory $d --log $O/logs/$s.graftm.log > $O/logs/$s.out 2>&1; then
    echo "done $s $(( $(date +%s) - t0 ))s placed $(cat $d/*/*_read_tax.tsv | wc -l)"
  else echo "FAILED $s (see logs/$s.out)"; fi
}
export -f one
printf '%s\n' "${files[@]}" | xargs -P $NPAR -I{} bash -c 'one {}'
echo "graft runs finished $(date): $(ls $O/*/*/*_read_tax.tsv 2>/dev/null | wc -l) of 72 samples with results"
# merge: one row per placed protein, and a lineage x sample count table
python3 - $O <<'PY'
import sys, os, glob, collections
O = sys.argv[1]
rows = []; counts = collections.defaultdict(collections.Counter); samples = []
for f in sorted(glob.glob(f"{O}/*/*/*_read_tax.tsv")):
    s = os.path.basename(os.path.dirname(os.path.dirname(f))); samples.append(s)
    for l in open(f):
        p, tax = l.rstrip("\n").split("\t")[:2]; rows.append((s, p, tax)); counts[tax][s] += 1
with open(f"{O}/rpsC_placements_72mg.tsv", "w") as fh:
    fh.write("sample\tprotein\tlineage\n")
    for r in rows: fh.write("\t".join(r) + "\n")
with open(f"{O}/rpsC_lineage_counts_72mg.tsv", "w") as fh:
    fh.write("lineage\t" + "\t".join(samples) + "\n")
    for tax in sorted(counts): fh.write(tax + "\t" + "\t".join(str(counts[tax][s]) for s in samples) + "\n")
print(f"merged: {len(samples)} samples, {len(rows)} placed proteins, {len(counts)} lineages")
PY
echo "all done $(date)"
