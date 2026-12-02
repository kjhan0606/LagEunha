#!/bin/bash
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
export OMP_NUM_THREADS=10 MKL_NUM_THREADS=10 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1
cd $R/chk3d_ts_def; taskset -c 1-10 ./solver params.dat > log-local 2>&1; echo "def rc=$?"
cd $R/chk3d_ts_split; GFS_VAR_TRACE_SPLIT=2 GFS_VAR_AV_SQUEEZE=2 taskset -c 1-10 ./solver params.dat > log-local 2>&1; echo "split rc=$?"
