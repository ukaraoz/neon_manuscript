#!/bin/bash
#SBATCH -J fp_drep98
#SBATCH -A m4915
#SBATCH -q regular
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -t 12:00:00
#SBATCH -o slurm-%j.out
#SBATCH -e slurm-%j.err
### dRep of the keiluweit floodplain MAGs (2,990 genomes: ersynthesis pooled bins + ESS-DIVE metaWRAP MAGs)
### 1) CheckM lineage_wf on all genomes (recomputed quality; pplacer threads capped to limit memory)
### 2) genomeInfo.csv from the CheckM table
### 3) dRep dereplicate: -comp 50 -con 10, primary 0.90 (Mash), secondary 0.98 (fastANI, strain level), -nc 0.10
set -euo pipefail
R=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/bins/drep_comp50con10_ani98_fastani
E=/global/homes/u/ukaraoz/bin/miniconda3/envs/checkm_drep
export PATH=$E/bin:$PATH
export CHECKM_DATA_PATH=/global/homes/u/ukaraoz/m3260/refdata/checkm
cd $R
echo "start $(date) on $(hostname)"; checkm 2>&1 | grep -m1 "CheckM v" || true; pip show drep 2>/dev/null | grep -i ^version || true

# 1) CheckM
if [ ! -s checkm/results.tsv ]; then
  rm -rf checkm
  checkm lineage_wf -x fa -t 128 --pplacer_threads 8 --tab_table -f checkm/results.tsv input/genomes checkm/out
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
dRep dereplicate drep -g input/genomes.txt --genomeInfo genomeInfo.csv \
  -comp 50 -con 10 -pa 0.90 -sa 0.98 -nc 0.10 --S_algorithm fastANI -p 128
echo "done $(date): $(ls drep/dereplicated_genomes | wc -l) dereplicated genomes"
