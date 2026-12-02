#!/bin/bash
# 2D KH from t=0 with the local closure: M=4 CORES=7-12 TSTOP=1.0
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_NO_CFL_RETRY=1"
IC=$(python3 -c "import json;print(json.load(open('runs/kh2d_v42_nb_fit_chord_pz/launch.json'))['ic'])")
o=kh2d_${VER:-v46}_local${M}${TAG:-}
python3 src2d/run2d.py --env src2d/env/kh.json --ic $IC --tstop ${TSTOP:-1.0} --params runs/kh2d_v42_nb_fit_chord_pz/params.dat --exe build2d/${VER:-v46}/native.exe --lib build2d/${VER:-v46}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B --set GFS_VAR_WEIGHT_LOCAL=$M $EXTRA > runs/local-$o.out 2>&1
