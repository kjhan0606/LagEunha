#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9"
for f in $FS; do
python3 src2d/run2d.py --env src2d/env/kh.json --ic runs/kh2d_v42_nb_fit_chord_pz/khout.010002.dat --tstop 1.375 --params runs/kh2d_v42_nb_fit_chord_pz/params.dat --exe build2d/v42/native.exe --lib build2d/v42/libpressure_variational.so --nice 10 --out runs/kh2d_v42_C4_hess${f}_t125 --cores $CORES $B --set GFS_VAR_HESSIAN_BOUND_FACTOR=$f > runs/local-kh2d_v42_C4_hess${f}_t125.out 2>&1
done
