#!/bin/bash
#SBATCH --time=0-10:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=5G            # Memory per node (peak ~1.6 GB measured locally)
#SBATCH --partition=large_336
#SBATCH --array=1-500       # 100 replicates x 5 (Ks = 0.1, 0.5, 1, 2, linear); each task runs constant, leaching and chemostat
                            # Ks already run: submit only linear with  sbatch --array=5-500:5 eff_Ks.sh

echo "Julia is about to run"
julia sim_Harvey_eff_Ks.jl
echo "Julia has finished running"
