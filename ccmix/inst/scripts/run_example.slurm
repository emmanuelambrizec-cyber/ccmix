#!/bin/bash
## SLURM template: runs one example script on one node.
##   sbatch --export=ALL,SCRIPT=example_fr2.R run_example.slurm
## Adjust the partition, time, memory and the environment activation to your cluster.
#SBATCH --job-name=ccmix
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30
#SBATCH --mem=120G
#SBATCH --time=24:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1   # one BLAS thread per forked worker
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate ccmix                                                   # the environment where ccmix is installed
SCRIPT=${SCRIPT:-example_fr2.R}
Rscript --vanilla "$SCRIPT" "$((SLURM_CPUS_PER_TASK - 1))"
