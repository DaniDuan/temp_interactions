#!/bin/bash
#SBATCH --time=0-02:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=4G            # reads one community file at a time
#SBATCH --partition=large_336
# usage: sbatch collect_facil.sh <set> [date]   (writes ../data/<date>/<set>/summary_facil.jld2; date defaults to 20261116)

julia collect_facil.jl "$1" "${2:-20261116}"
