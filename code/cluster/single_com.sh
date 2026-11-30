#!/bin/bash
#SBATCH --time=0-12:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=8   # αii and Σαij fits run in 8 threads
#SBATCH --mem=8G            # Memory per node
#SBATCH --partition=large_336
# usage: sbatch single_com.sh <set>   (example community, seed 6, 0-37 °C, then αii and Σαij TPC fits)

echo "Julia is about to run: single_com.jl $1"
julia -t 8 single_com.jl "$1"
echo "Julia has finished running"
