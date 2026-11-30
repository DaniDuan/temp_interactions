#!/bin/bash
#SBATCH --time=0-10:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=5G            # Memory per node
#SBATCH --partition=large_336
#SBATCH --array=1-999       # one community per task (the Llevels set is submitted with --array=1-994, 7 levels x 142)
# usage: sbatch sim_set.sh <set>   (sets in run_sets.jl)

echo "Julia is about to run: sim_set.jl $1, task $SLURM_ARRAY_TASK_ID"
julia sim_set.jl "$1"
echo "Julia has finished running"
