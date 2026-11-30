#!/bin/bash
#SBATCH --time=0-06:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=5G            # 1G was OOM-killed in the 2026-11-04 run
#SBATCH --partition=large_336
#SBATCH --array=1-990       # 10 αij per task
# usage: sbatch fit_ij.sh <set>   (needs single_com.jl <set> to have finished)

echo "Julia is about to run: fit_ij.jl $1, task $SLURM_ARRAY_TASK_ID"
julia fit_ij.jl "$1"
echo "Julia has finished running"
