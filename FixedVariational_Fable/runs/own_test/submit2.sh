#!/bin/bash
# the ownership bound of v233 (k = 10): from t = 0 in segments, and the restart at t = 10.5
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
{ echo "b10_t0 $(sbatch --parsable --job-name=LAGFORCE_own_b10_t0 --export=ALL,TAG=b10_t0,VER=v233,EXTRA="--set GFS_VAR_OWNERSHIP_BOUND=10" runs/own_test/chain0.sbatch)"
  echo "b10_restart $(sbatch --parsable --job-name=LAGFORCE_own_b10_restart --export=ALL,TAG=b10_restart,VER=v233,EXTRA="--set GFS_VAR_OWNERSHIP_BOUND=10" runs/own_test/job2.sbatch)"; } | tee -a runs/own_test/submitted.txt
