#!/bin/bash
# 2D Sedov with the local weight closure: MS="4 8" CORES=1-6 VER=v45 [EXTRA="--set X=Y"] [TAG=_x]
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=1 --set GFS_VAR_AV_STRAIN_SWITCH=2 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9"
V=build2d/${VER:-v45}
for m in $MS; do
o=sedov2d_${VER:-v45}_local${m}${TAG:-}
python3 src2d/run2d.py --env src2d/env/sedov2d.json --ic /gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat --tstop 0.1 --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B --set GFS_VAR_WEIGHT_LOCAL=$m $EXTRA > runs/local-$o.out 2>&1
done
