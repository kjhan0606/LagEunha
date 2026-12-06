#!/bin/bash
# submit the three restart tests (Re 20 cylinder, t=10.5 -> 11, v232)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
sub(){ local tag=$1; shift; sbatch --parsable --job-name=LAGFORCE_own_$tag --export=ALL,TAG=$tag,EXTRA="$*" runs/own_test/job.sbatch; }
{ echo "own_ms0 $(sub own_ms0 --set GFS_VAR_OWNERSHIP_LOCAL=1 --set GFS_VAR_METRIC_SPLIT=0)"
  echo "ms0 $(sub ms0 --set GFS_VAR_METRIC_SPLIT=0)"
  echo "elastic $(sub elastic --set GFS_VAR_CONTACT_ELASTIC=1)"; } | tee -a runs/own_test/submitted.txt
