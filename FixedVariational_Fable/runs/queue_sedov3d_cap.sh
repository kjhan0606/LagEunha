#!/bin/bash
# 3D Sedov from the regular lattice to t=0.024 with the compiled defaults (solver_cd61a = cd60a + timers), 12 threads on cores 16-27,
# one after the other: (B) without the hand-set cap of the macro step (maximum dt = dump interval 0.002), (A) with the cap 6.25e-5 of the
# earlier runs. Purpose: cost on one machine with one thread count, and what the least-work rule chooses when the cap is not hand-set.
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
while [ -d /proc/$1 ] && [ "$(readlink /proc/$1/cwd)" = "$R/diag_sedov3d_regular_timing" ]; do sleep 5; done
export OMP_NUM_THREADS=12 MKL_NUM_THREADS=12 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1 LAG3D_PATCH_TIMING=1
for d in sedov3d_regular_nocap sedov3d_regular_adopted_local12; do
  cd $R/$d; date > started; taskset -c 16-27 ./solver params.dat > log-local 2>&1; echo "rc=$?" > finished; date >> finished
done
