#!/bin/bash
## Submits the Monte Carlo study as 9 SLURM job arrays (3 settings x 3 sample sizes), one task per replicate.
## Run from replication/simulation:
##   bash slurm/submit_all.sh pilot           # replicate 1 of each case (9 tasks): checks the environment and the times
##   bash slurm/submit_all.sh 2-100           # the remaining replicates
##   bash slurm/submit_all.sh 1-100 FR2 1500  # one case only (any range)
## MAXC = maximum number of tasks of one array running at the same time (default 20).
## A replicate that stops early (time limit, node failure) resumes from its checkpoints when submitted again.
set -e
RANGE=${1:-pilot}; [ "$RANGE" = "pilot" ] && RANGE=1
MAXC=${MAXC:-20}
CASES="MIX FR1 FR2"; NS="500 1000 1500"
[ -n "$2" ] && CASES="$2"; [ -n "$3" ] && NS="$3"
mkdir -p logs
for SET in $CASES; do for N in $NS; do
  case $N in 500) T=06:00:00;; 1000) T=12:00:00;; 1500) T=24:00:00;; esac
  sbatch --job-name=MC_${SET}${N} --time=$T --array=${RANGE}%${MAXC} \
         --export=ALL,SET=${SET},N=${N} slurm/replicate_array.slurm
done; done
squeue -u $USER
