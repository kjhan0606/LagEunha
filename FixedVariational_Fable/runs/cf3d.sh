#!/bin/bash
# 3D run of build $3 (default solver_cd74a: factored coupled_frequency) in runs/cf${4}_$1: $1 = test (noh3d|sedov3d), $2 = cores (16), extra env from the caller; CPU time by bash time
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
d=$R/cf${4}_$1; mkdir -p $d && cd $d || exit 1
cp -p $R/kg_$1/params.dat $R/kg_$1/ic.l3d . ; cp -p $R/../build/${3:-solver_cd74a} solver
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: 3D coupled-frequency factored form test\nDO_NOT_CANCEL\n' > OWNER.txt
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close LAG3D_DYNAMIC_VARIATIONAL=1 OMP_WAIT_POLICY=passive
s=$(date +%s); TIMEFORMAT='%R real %U user %S sys'; tm=$( { time taskset -c $2 ./solver params.dat > log-local 2> log-err; } 2>&1 ); rc=$?
echo "[$(date "+%Y-%m-%d %H:%M")] cf3d$4 $1 ${3:-solver_cd74a} (REF=${LAG3D_COUPLED_REF:-0}): rc=$rc $tm, 16 threads cores $2" >> $R/JOBS.txt
