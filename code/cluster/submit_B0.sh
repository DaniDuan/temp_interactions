#!/bin/bash
# Sensitivity of the community results to the mean log u₀ and log m₀ (round grid, step 0.15): 9 run sets B0_* (see run_sets.jl),
# 999 communities each, then processing. No example communities / TPC fits.
# Run in the background on the login node, so it keeps going after you log out (retries while the queue is full):
#   nohup bash submit_B0.sh > submit_B0.log 2>&1 &
log=submitted_jobs.txt; touch $log

sub() {
  local id
  until id=$(sbatch --parsable "$@" 2>/tmp/sbatch_err_$$); do
    echo "$(date '+%F %T') sbatch refused ($(tail -n 1 /tmp/sbatch_err_$$)), retrying in 10 min: sbatch $*" >&2; sleep 600
  done
  echo $id
}
done_already() { grep -q "^$1" $log; }

for u in u095 u080 u065; do
  for m in m165 m150 m135; do
    s=B0_${u}_${m}
    done_already "$s:" && continue
    sim=$(sub sim_set.sh $s); proc=$(sub --dependency=afterany:$sim process_set.sh $s)
    echo "$s: sim $sim, process $proc" | tee -a $log
  done
done
echo "$(date '+%F %T') everything submitted"
