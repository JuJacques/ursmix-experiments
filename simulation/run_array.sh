#!/bin/bash
# SLURM array job for the full simulation study: 1800 data sets (6 scenarios x 3 sizes x 100
# replicates), one data set per task by default. Adapt the partition, the module line and the limits
# to the server. Finished data sets are skipped, so the job can be resubmitted after an interruption.
#SBATCH --job-name=ursmix-sim
#SBATCH --array=1-1800%200
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=04:00:00
#SBATCH --output=logs/sim_%A_%a.out

# module load R            # if R is provided as a module on the server
export IDS_PER_TASK=1      # data sets per task; with a value v, use --array=1-$((1800 / v))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p logs results
Rscript sim_full.R          # reads SLURM_ARRAY_TASK_ID; results in ./results
