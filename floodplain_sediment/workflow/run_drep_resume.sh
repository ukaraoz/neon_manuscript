#!/bin/bash
### Resume the floodplain dRep run (see run_drep.slurm) after the first interactive job timed out during CheckM analyze.
### Reuses checkm/out/lineage.ms and the placement tree (checkm/out/storage); never deletes checkm/.
###   1) checkm analyze (all bins again: analyze cannot continue a partial run) + checkm qa -> checkm/results.tsv
###   2) genomeInfo.csv
###   3) dRep dereplicate: -comp 50 -con 10, primary 0.90 (Mash), secondary 0.98 (fastANI), -nc 0.10
### Each step is skipped if its output already exists, so the script can be re-run in a later allocation.
### Run inside an allocation, e.g. salloc -N 1 -C cpu -q interactive -t 04:00:00 -A m4915 srun bash run_drep_resume.sh
set -euo pipefail
R=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/bins/drep_comp50con10_ani98_fastani
E=/global/homes/u/ukaraoz/bin/miniconda3/envs/checkm_drep
export PATH=$E/bin:$PATH
export CHECKM_DATA_PATH=/global/homes/u/ukaraoz/m3260/refdata/checkm
T=${THREADS:-256}
cd $R
echo "start $(date) on $(hostname), $T threads"
[ -s checkm/out/lineage.ms ] || { echo "ABORT: checkm/out/lineage.ms missing"; exit 1; }

# 1) CheckM analyze + qa
if [ ! -s checkm/results.tsv ]; then
  if [ ! -s checkm/out/storage/bin_stats.analyze.tsv ]; then
    echo "checkm analyze $(date)"
    checkm analyze -x fa -t $T checkm/out/lineage.ms input/genomes checkm/out
  fi
  echo "checkm qa $(date)"
  checkm qa -t $T --tab_table -f checkm/results.tsv checkm/out/lineage.ms checkm/out
fi
echo "checkm done $(date): $(( $(wc -l < checkm/results.tsv) - 1 )) genomes"

# 2) genomeInfo.csv (genome = file name incl. .fa, as dRep expects)
python - <<'PY'
import csv
rows = list(csv.DictReader(open("checkm/results.tsv"), delimiter="\t"))
with open("genomeInfo.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["genome", "completeness", "contamination", "strain_heterogeneity"])
    for r in rows: w.writerow([r["Bin Id"] + ".fa", r["Completeness"], r["Contamination"], r["Strain heterogeneity"]])
print("genomeInfo rows:", len(rows))
PY

# 3) dRep
if [ ! -d drep/dereplicated_genomes ] || [ ! -s drep/data_tables/Wdb.csv ]; then
  echo "dRep $(date)"
  dRep dereplicate drep -g input/genomes.txt --genomeInfo genomeInfo.csv \
    -comp 50 -con 10 -pa 0.90 -sa 0.98 -nc 0.10 --S_algorithm fastANI -p $T
fi
echo "done $(date): $(ls drep/dereplicated_genomes | wc -l) dereplicated genomes"
