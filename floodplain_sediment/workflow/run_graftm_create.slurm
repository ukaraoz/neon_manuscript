#!/bin/bash
#SBATCH -J rpsC_gpkg
#SBATCH -A m4915
#SBATCH -q regular
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -t 24:00:00
#SBATCH -o slurm-%j.out
#SBATCH -e slurm-%j.err
### Build the rpsC (ribosomal protein uS3) GraftM package from GTDB r232 species representatives.
### References: build/rpsC_refs_cap2.faa (46,969 seqs = up to 2 per genus from 95% aa clusters + 1 fill-in for
###   each genus without a representative; all 34,928 GTDB r232 genera covered; bacteria + archaea).
### Search HMMs: rpS3_Diamond2019 (first, so GraftM applies --cut_tc), TIGR01009 (bacterial), TIGR01008 (archaeal).
set -euo pipefail
P=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/rpsC_graftm_pkg
H=/global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/rpsC_hmm_compare
export PATH=/global/homes/u/ukaraoz/bin/miniconda3/envs/graftm/bin:$PATH
cd $P
echo "start $(date) on $(hostname) | $(graftM --version 2>&1 | tail -1)"
graftM create \
  --sequences build/rpsC_refs_cap2.faa \
  --taxonomy build/rpsC_refs_cap2.taxonomy.tsv \
  --search_hmm_files $H/rpS3_Diamond2019.hmm $H/TIGR01009.hmm $H/TIGR01008.hmm \
  --threads 128 \
  --log graftm_create.log \
  --output rpsC.GTDB_r232.cap2.gpkg
echo "done $(date)"; ls -la rpsC.GTDB_r232.cap2.gpkg; cat rpsC.GTDB_r232.cap2.gpkg/CONTENTS.json
