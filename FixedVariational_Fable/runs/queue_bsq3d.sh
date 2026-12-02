#!/bin/bash
# 3D with the spline target + head-on repulsion (solver_cd64a, GFS_VAR_TRACE_SPLIT=2 GFS_VAR_AV_SQUEEZE=2): glass Sedov to 0.008, Noh 64^3 to 1.0
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
export OMP_NUM_THREADS=10 MKL_NUM_THREADS=10 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1 GFS_VAR_TRACE_SPLIT=2 GFS_VAR_AV_SQUEEZE=2
for d in bsq_sedov3d bsq_noh3d; do cd $R/$d; taskset -c 1-10 ./solver params.dat > log-local 2>&1; echo "$d rc=$?"; done
