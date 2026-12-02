#!/bin/bash
# Regressions of v115 / solver_cd50a with GFS_VAR_METRIC_SPLIT=2 + GFS_VAR_AV_SQUEEZE=1 on cores 41-46:
# 2D Sedov, 2D Noh, 3D Sedov (unified flags of the references runs/bk_sedov_u, runs/noh2d_v110_u_rp09_t0.6, runs/sedov3d_cd48_close).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
M=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research
U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_METRIC_SPLIT=2 --set GFS_VAR_AV_SQUEEZE=1"
VER=v115 bash runs/bk_test.sh sedov_sqms sedov $M/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat 0.1 41-46 $U
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1"
python3 src2d/run2d.py --env src2d/env/gresho.json --ic runs/noh2d_ic/rp09/khout.000001.dat --params runs/noh2d_ic/rp09/params.dat --tstop 0.6 --exe build2d/v115/native.exe --lib build2d/v115/libpressure_variational.so --nice 10 --out runs/noh2d_v115_sqms_rp09_t0.6 --cores 41-46 --dump-dt 0.2 $B $U --set GFS_MATERIAL_DT=0.002 --set GFS_VAR_PRESCRIBED_ORBIT_ID=2608 --set GFS_VAR_PRESCRIBED_RADIAL=1 --set GFS_VAR_CENTRAL_CX=1 --set GFS_VAR_CENTRAL_CY=1 --set GFS_VAR_PRESCRIBED_RMIN=100 --set GFS_VAR_PRESCRIBED_RMAX=0 > runs/local-noh2d_v115_sqms_rp09_t0.6.out 2>&1
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BLOCK_KDK=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
bash runs/local3d_run.sh sedov3d_cd50_sqms 41-46 6 $E GFS_VAR_METRIC_SPLIT=2 GFS_VAR_AV_SQUEEZE=1
echo done
