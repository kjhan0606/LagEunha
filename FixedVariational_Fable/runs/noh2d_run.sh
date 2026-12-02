#!/bin/bash
# 2D Noh 64^2 to t=0.6 (IC runs/noh2d_ic/rp09), unified flags + extra switches:  noh2d_run.sh <build> <tag> <cores> [--set K=V ...]
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
v=$1; tag=$2; cores=$3; shift 3
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1"
U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1"
python3 src2d/run2d.py --env src2d/env/gresho.json --ic runs/noh2d_ic/rp09/khout.000001.dat --params runs/noh2d_ic/rp09/params.dat --tstop 0.6 --exe build2d/$v/native.exe --lib build2d/$v/libpressure_variational.so --nice 10 --out runs/noh2d_${v}_${tag}_rp09_t0.6 --cores $cores --dump-dt 0.2 $B $U "$@" --set GFS_MATERIAL_DT=0.002 --set GFS_VAR_PRESCRIBED_ORBIT_ID=2608 --set GFS_VAR_PRESCRIBED_RADIAL=1 --set GFS_VAR_CENTRAL_CX=1 --set GFS_VAR_CENTRAL_CY=1 --set GFS_VAR_PRESCRIBED_RMIN=100 --set GFS_VAR_PRESCRIBED_RMAX=0 > runs/local-noh2d_${v}_${tag}_rp09_t0.6.out 2>&1
OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 analysis/noh2d_score.py $(ls runs/noh2d_${v}_${tag}_rp09_t0.6/khout.*.dat | tail -n 1) | tail -n 1
