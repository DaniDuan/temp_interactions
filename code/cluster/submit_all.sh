#!/bin/bash
# Submits the main batch of simulations (run sets in run_sets.jl). Run once, from this folder:
#   bash submit_all.sh
# The other run sets in the paper are submitted separately (all from this folder):
#   trait-mean grids:              nohup bash submit_B0.sh > submit_B0.log 2>&1 &   and   nohup bash submit_E.sh > submit_E.log 2>&1 &
#   leakage changing with T:       sbatch sim_Lslope.sh, then sbatch process_set.sh Lrise 20261119 (and Lfall)
#   trade-off of Lax et al.:       sbatch sim_set.sh rhoLax87, then sbatch process_set.sh rhoLax87 20261120
#   few supplied resources:        for s in chemo_sup1 chemo_sup5 chemo_sup25; do sbatch sim_set.sh $s; done,
#                                  then sbatch process_set.sh <set> 20261126 and sbatch collect_facil.sh <set> 20261126 for each
#                                  (and sbatch collect_facil.sh chemo)
# Processing and αij fitting jobs wait for the jobs they need (--dependency), so nothing else has to be submitted by hand.
# Job IDs are written to submitted_jobs.txt.
set -e
log=submitted_jobs.txt; : > $log

## 999-community runs (0-30 °C), each followed by its summary files (process_div_sta.jl)
for s in main rho0 rho1 leach chemo nol_const nol_leach nol_chemo random minoverlap; do
  sim=$(sbatch --parsable sim_set.sh $s)
  proc=$(sbatch --parsable --dependency=afterany:$sim process_set.sh $s)
  echo "$s: sim $sim, process $proc" | tee -a $log
done
sim=$(sbatch --parsable --array=1-994 sim_set.sh Llevels)   # 7 leakage levels x 142 communities (Slurm arrays stop at index 1000)
proc=$(sbatch --parsable --dependency=afterany:$sim process_set.sh Llevels)
echo "Llevels: sim $sim, process $proc" | tee -a $log

## single example community (0-37 °C) with TPC fits: αii and Σαij in single_com, then 990 αij tasks, then collect
for s in main rho0 rho1 leach chemo nol_const nol_leach nol_chemo; do
  sc=$(sbatch --parsable single_com.sh $s)
  fij=$(sbatch --parsable --dependency=afterok:$sc fit_ij.sh $s)
  col=$(sbatch --parsable --dependency=afterany:$fij collect_ij.sh $s)
  echo "$s single community: sim+αii $sc, αij fits $fij, collect $col" | tee -a $log
done

## Monod uptake test, then its summary
ks=$(sbatch --parsable eff_Ks.sh)
kp=$(sbatch --parsable --dependency=afterany:$ks process_test_Ks.sh)
echo "Monod: sim $ks, process $kp" | tee -a $log
echo "all submitted; check with  squeue -u \$USER"
