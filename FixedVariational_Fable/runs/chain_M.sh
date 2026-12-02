#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9"
V=build2d/${VER:-v44}
for m in $MS; do
python3 src2d/run2d.py --env src2d/env/gresho.json --ic runs/gresho2d_v13_NABS2/khout.002402.dat --tstop 0.6 --params runs/gresho2d_v13_NABS2/params.dat --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out runs/gresho2d_${VER:-v44}_local${m}${TAG:-}_t03 --cores $CORES $B --set GFS_VAR_WEIGHT_LOCAL=$m $EXTRA > runs/local-gresho2d_${VER:-v44}_local${m}${TAG:-}_t03.out 2>&1
done
