#!/bin/bash
#SBATCH --time=0-10:00:00   # Maximum time limit
#SBATCH --ntasks=1          # Number of tasks
#SBATCH --cpus-per-task=1   # Number of CPU cores per task
#SBATCH --mem=5G            # Memory per node
#SBATCH --partition=large_336
#SBATCH --array=1-300       # 1-100 Lrise, 101-200 Lfall, 201-300 Lconst (sim_Lslope.jl)
# usage: sbatch sim_Lslope.sh
# then:  sbatch process_set.sh Lrise 20261119; sbatch process_set.sh Lfall 20261119; sbatch process_set.sh Lconst 20261119

echo "Julia is about to run: sim_Lslope.jl, task $SLURM_ARRAY_TASK_ID"
julia sim_Lslope.jl
echo "Julia has finished running"
