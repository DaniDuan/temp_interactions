#!/bin/bash
#SBATCH --time=0-08:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=32G           # collects all αij of 999 communities x 31 temperatures (several GB)
#SBATCH --partition=large_336
# usage: sbatch process_set.sh <set> [date]   (summary files into ../data/<date>/<set>/; date defaults to the current run, 20261116)
d=${2:-20261116}

echo "Julia is about to run: process_div_sta.jl ../data/$d/$1/"
julia process_div_sta.jl "../data/$d/$1/"
echo "Julia has finished running"
