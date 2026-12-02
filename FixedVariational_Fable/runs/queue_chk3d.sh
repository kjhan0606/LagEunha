#!/bin/bash
# 3D check of the patch against whole-mesh ticks: one macro step of the regular-lattice Sedov from t=0 (cap 6e-4) with the compiled
# default (GFS_VAR_BLOCK_REGION=3) and with whole-mesh ticks (GFS_VAR_BLOCK_REGION=0); cores 16-27.
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
export OMP_NUM_THREADS=12 MKL_NUM_THREADS=12 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1
for m in 3 0; do cd $R/chk3d_region$m; GFS_VAR_BLOCK_REGION=$m taskset -c 16-27 ./solver params.dat > log-local 2>&1; echo "region $m rc=$?"; done
