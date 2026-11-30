#!/bin/bash
# Sensitivity of the community results to the mean activation energies E_u, E_m: 9 run sets E_* (see run_sets.jl),
# 999 communities each, then processing. No example communities / TPC fits.
# Run in the background on the login node, so it keeps going after you log out (retries while the queue is full):
#   nohup bash submit_E.sh > submit_E.log 2>&1 &
log=submitted_jobs.txt; touch $log

sub() {
  local id
  until id=$(sbatch --parsable "$@" 2>/tmp/sbatch_err_$$); do
    echo "$(date '+%F %T') sbatch refused ($(tail -n 1 /tmp/sbatch_err_$$)), retrying in 10 min: sbatch $*" >&2; sleep 600
  done
  echo $id
}
done_already() { grep -q "^$1" $log; }

for u in Eu070 Eu080 Eu090; do
  for m in Em050 Em060 Em070; do
    s=E_${u}_${m}
    done_already "$s:" && continue
    sim=$(sub sim_set.sh $s); proc=$(sub --dependency=afterany:$sim process_set.sh $s)
    echo "$s: sim $sim, process $proc" | tee -a $log
  done
done
echo "$(date '+%F %T') everything submitted"
