#!/bin/bash
# Athena++ (external/athena, kh.cpp iprob=4) Lecoanet+2016 KH, Re=1e5, at the resolutions of our runs for a same-resolution
# comparison: usage athena_lec.sh <nx> <drho> <threads>  -> external/athena_runs/A<nx>_d<drho> (restart-safe from the last .rst)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; nx=$1; dr=$2; th=$3
d=$R/external/athena_runs/A${nx}_d${dr}; mkdir -p $d; cd $d
printf "project: LagForce FixedVariational (Claude session)\npurpose: Athena++ Lecoanet KH A$nx drho=$dr, same-resolution reference for the dynamic variational runs\nDO_NOT_CANCEL\n" > OWNER.txt
export OMP_NUM_THREADS=$th OMP_PROC_BIND=false
rst=$(ls lec.*.rst 2>/dev/null | tail -1)
if [ -n "$rst" ]; then
  $R/external/athena/bin/athena -r $rst mesh/num_threads=$th >> log 2>&1
else
  $R/external/athena/bin/athena -i $R/external/athena_runs/athinput.lecoanet mesh/nx1=$nx mesh/nx2=$((2*nx)) problem/drho_rho0=$dr mesh/num_threads=$th > log 2>&1
fi
rc=$?; echo "[$(date '+%Y-%m-%d %H:%M')] athena_lec A${nx}_d${dr}: rc=$rc ($(tail -1 lec.hst | awk '{print "t="$1}'))" >> $R/runs/JOBS.txt
