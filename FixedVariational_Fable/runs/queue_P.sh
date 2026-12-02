#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -aq '"rc"' runs/local-gresho2d_v45_local16_t03.out 2>/dev/null; do sleep 20; done
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9"
python3 src2d/run2d.py --env src2d/env/kh.json --ic runs/kh2d_v42_nb_fit_chord_pz/khout.008001.dat --tstop 2.0 --params runs/kh2d_v42_nb_fit_chord_pz/params.dat --exe build2d/v46/native.exe --lib build2d/v46/libpressure_variational.so --nice 10 --out runs/kh2d_v46_local4_t1 --cores 31,60-63 $B --set GFS_VAR_WEIGHT_LOCAL=4 > runs/local-kh2d_v46_local4_t1.out 2>&1
