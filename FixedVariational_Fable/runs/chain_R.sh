#!/bin/bash
# 2D KH continuation from the local m=4 state at t=1.25: M=8 CORES=13-18 TAG=_coupled EXTRA="--set GFS_VAR_BOUND_COUPLED=1"
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_NO_CFL_RETRY=1"
o=kh2d_v49_local${M}${TAG:-}_t125
python3 src2d/run2d.py --env src2d/env/kh.json --ic runs/kh2d_v46_local4_t1/khout.002071.dat --tstop ${TSTOP:-2.0} --params runs/kh2d_v42_nb_fit_chord_pz/params.dat --exe build2d/v49/native.exe --lib build2d/v49/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B --set GFS_VAR_WEIGHT_LOCAL=$M $EXTRA > runs/local-$o.out 2>&1
