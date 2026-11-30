#!/bin/bash
#SBATCH --time=0-01:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=4G            # Memory per node
#SBATCH --partition=large_336
# usage: sbatch collect_ij.sh <set>   (writes ../results/20261116/<set>/αij_fitted.csv; prints missing fit_ij tasks)

julia collect_ij.jl "$1"
