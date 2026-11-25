#!/bin/bash
#SBATCH -J fp_drep98_resume
#SBATCH -A m4915
#SBATCH -q regular
#SBATCH -C cpu
#SBATCH -N 1
#SBATCH -t 12:00:00
#SBATCH -o slurm-%j.out
#SBATCH -e slurm-%j.err
### Batch wrapper for run_drep_resume.sh (CheckM analyze + qa from the saved lineage.ms, genomeInfo.csv, dRep), 128 threads.
export THREADS=128
bash /global/cfs/cdirs/m4915/ersynthesis/floodplain_sediment/data/bins/drep_comp50con10_ani98_fastani/run_drep_resume.sh
