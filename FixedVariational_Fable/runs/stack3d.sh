#!/bin/bash
# poor man's profile of the late 3D Noh phase: rerun runs/time_noh3d setup in runs/stack_noh3d, sample thread stacks with eu-stack
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
d=$R/stack_noh3d; mkdir -p $d/st && cd $d || exit 1
cp -p $R/kg_noh3d/params.dat $R/kg_noh3d/ic.l3d . ; cp -p $R/sq_noh3d/solver .
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: 3D stack sampling\nDO_NOT_CANCEL\n' > OWNER.txt
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close LAG3D_DYNAMIC_VARIATIONAL=1
taskset -c 104-119 ./solver params.dat > log-local 2> log-err &
pid=$!; sleep 190
for k in $(seq 1 45); do [ -d /proc/$pid ] || break; eu-stack -p $pid > st/s$k.txt 2>/dev/null; sleep 1.5; done
wait $pid; echo "[$(date '+%Y-%m-%d %H:%M')] stack3d noh3d: rc=$? samples=$(ls st | wc -l)" >> $R/JOBS.txt
