#!/bin/bash
# The adopted configuration as the compiled default (1D p29, 2D v134, 3D solver_cd60a): runs WITHOUT any switch must equal the runs with the
# explicit adopted flags; with the explicit pre-adoption flags they must equal the earlier results.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
( cd runs1d; rm -rf A_DEFAULTS; taskset -c 29 python3 run_suite_c29.py A_DEFAULTS ../src1d/build/p29 > A_DEFAULTS.out 2>&1; echo 1d done ) &
( python3 src2d/run2d.py --env src2d/env/sedov2d.json --ic /gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat --tstop 0.1 --exe build2d/v134/native.exe --lib build2d/v134/libpressure_variational.so --nice 10 --out runs/defaults_sedov2d_t0.1 --cores 13-18 > runs/local-defaults_sedov2d_t0.1.out 2>&1; echo 2d done ) &
( cd runs; d=defaults_sound16; rm -rf $d; mkdir $d; cp sound3d_n16_var/ic.l3d sound3d_n16_var/params.dat $d/; cp ../build/solver_cd60a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256)
  cd $d; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1; taskset -c 19 ./solver params.dat > log-local 2>&1
  cd ..; d=defaults_sedov3d; rm -rf $d; mkdir $d; cp sedov3d_cd48_close/ic.l3d $d/; sed 's/^define Hydro3D t_end .*/define Hydro3D t_end       = 0.002/' sedov3d_cd48_close/params.dat > $d/params.dat; cp ../build/solver_cd60a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256)
  cd $d; export OMP_NUM_THREADS=6 MKL_NUM_THREADS=6 OMP_PLACES=cores OMP_PROC_BIND=close; taskset -c 19-24 ./solver params.dat > log-local 2>&1; echo 3d done ) &
wait; echo done
