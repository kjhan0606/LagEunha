#!/bin/bash
# 2D suite in the 1D/3D configuration: whole-mesh ticks (no patch) + row bound of the coupled operator (mode 1).
#   suite_u.sh kh|gs|rt   (cores fixed per slot)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
M=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research
U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_BLOCK_REGION=0 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1"
case $1 in
 kh) TEST=khi IC0=$M/OriginalPVVariationalKH_20261119_v1/initial/initial.dat TARGETS=".6 1.0 1.2 1.725 2.1 2.2 2.3 2.4 2.5" CORES=41-46 VER=v110 TAG=_inviscid_u EXTRA="$U" bash runs/chain_PAPER.sh;;
 gs) IC0=$M/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/khout.000001.dat TARGETS=".6 1.2 1.8 2.4 3.0" CORES=47-52 VER=v110 TAG=_u EXTRA="$U" bash runs/chain_GLONG2.sh
     VER=v110 bash runs/bk_test.sh sedov_u sedov $M/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat 0.1 47-52 $U
     B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1"
     python3 src2d/run2d.py --env src2d/env/gresho.json --ic runs/noh2d_ic/rp09/khout.000001.dat --params runs/noh2d_ic/rp09/params.dat --tstop 0.6 --exe build2d/v110/native.exe --lib build2d/v110/libpressure_variational.so --nice 10 --out runs/noh2d_v110_u_rp09_t0.6 --cores 47-52 --dump-dt 0.2 $B $U --set GFS_MATERIAL_DT=0.002 --set GFS_VAR_PRESCRIBED_ORBIT_ID=2608 --set GFS_VAR_PRESCRIBED_RADIAL=1 --set GFS_VAR_CENTRAL_CX=1 --set GFS_VAR_CENTRAL_CY=1 --set GFS_VAR_PRESCRIBED_RMIN=100 --set GFS_VAR_PRESCRIBED_RMAX=0 > runs/local-noh2d_v110_u_rp09_t0.6.out 2>&1;;
 rt) NAME=rt_u TEST=rt IC0=$M/OriginalPVVariationalRT_20261118_v1/ic_fixed_mass/initial.dat TARGETS="0.25 0.5 0.75 1.0 1.25 1.5 1.75 2.0 2.25 2.5 2.75 3.0 3.25 3.5 3.75 4.0" CORES=53-58 VER=v110 EXTRA="$U --set GFS_MATERIAL_DT=0.00025 --set GFS_VAR_OWNERSHIP_WALL=0 --set GFS_VAR_GRAVITY_WALL_LEVERAGE=0" bash runs/chain_BK.sh;;
esac
