#!/bin/bash
# poor man's profile of 3D Sedov with the adopted default (solver_cd73a), 8 threads on cores 104-111: eu-stack samples every 2 s over the whole run
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
d=$R/stack_sedov3d_cd73a; mkdir -p $d/st && cd $d || exit 1
cp -p $R/kg_sedov3d/params.dat $R/kg_sedov3d/ic.l3d . ; cp -p $R/../build/solver_cd73a solver
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: 3D stack sampling\nDO_NOT_CANCEL\n' > OWNER.txt
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close LAG3D_DYNAMIC_VARIATIONAL=1 OMP_WAIT_POLICY=passive
taskset -c 104-111 ./solver params.dat > log-local 2> log-err &
pid=$!; sleep 15
for k in $(seq 1 150); do [ -d /proc/$pid ] || break; eu-stack -p $pid > st/s$k.txt 2>/dev/null; sleep 2; done
wait $pid; echo "[$(date '+%Y-%m-%d %H:%M')] stack3d_sedov cd73a: rc=$? samples=$(ls st | wc -l)" >> $R/JOBS.txt
