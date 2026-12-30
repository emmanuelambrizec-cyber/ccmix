#!/bin/bash
## One array task = one replicate r = SLURM_ARRAY_TASK_ID of the case (SET, N).
## SET and N, the time limit and the array range are set by submit_all.sh.
## Submit from replication/simulation (the working directory of the jobs).
## The study was run with 16 CPUs per task (15 workers); the results do not depend on the number of workers.
## Adapt the partition and the environment activation to your cluster.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err
#SBATCH --export=ALL

## one thread per worker
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

## workers (one core is left free)
export N_WORKERS=$((SLURM_CPUS_PER_TASK-1))

echo "Job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} on ${SLURM_JOB_NODELIST} | case ${SET} n=${N} r=${SLURM_ARRAY_TASK_ID} | N_WORKERS=${N_WORKERS}"
date

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate ccmix

Rscript --vanilla run_replicate.R "${SET}" "${N}" "${SLURM_ARRAY_TASK_ID}" "${N_WORKERS}"
status=$?
echo "Finished at: $(date) with status ${status}"
exit ${status}
