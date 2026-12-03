#!/bin/bash
# 3D run with the vertex-ball candidate search (solver_cd72i, LAG3D_TESS_BALL=1): $1 = test (noh3d|sedov3d), $2 = cores, extra env from $EXTRA
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
d=$R/ball${3}_$1; mkdir -p $d && cd $d || exit 1
cp -p $R/kg_$1/params.dat $R/kg_$1/ic.l3d . ; cp -p $R/../build/solver_cd72i solver
printf 'project: LagForce FixedVariational_Fable_20261125_v1\npurpose: 3D vertex-ball candidate search test\nDO_NOT_CANCEL\n' > OWNER.txt
export OMP_NUM_THREADS=16 MKL_NUM_THREADS=16 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_TESS_BALL=1 LAG3D_TESS_DIAG=1
s=$(date +%s); taskset -c $2 ./solver params.dat > log-local 2> log-err; rc=$?
echo "[$(date "+%Y-%m-%d %H:%M")] ball3d$3 $1 (LOCALW=${LAG3D_TESS_LOCALW:-0} BIN_RADIUS=${LAG3D_BIN_RADIUS:-0}): rc=$rc wall=$(( $(date +%s)-s )) s, 16 threads; last snapshot identical to tdiag/time run: $(cmp -s snap_000004.l3d $R/time_$1/snap_000004.l3d && echo yes || echo NO)" >> $R/JOBS.txt
