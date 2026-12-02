#!/bin/bash
# RT with the centroid potential (the RT law before 2026-11-27), final candidate + pair blocks, no wall option, restartable segments:
#   IC0=<checkpoint> TARGETS="1.5 ... 4.0" CORES=7-12 VER=v79 TAG=_centroid EXTRA=
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
P=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalRT_20261118_v1/ic_fixed_mass/params.dat
ic=$IC0
for t in $TARGETS; do
  o=rt2d_${VER:-v79}${TAG:-_centroid}_t$t
  python3 src2d/run2d.py --env src2d/env/rt.json --ic $ic --params $P --tstop $t --exe build2d/${VER:-v79}/native.exe --lib build2d/${VER:-v79}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B --set GFS_VAR_OWNERSHIP_WALL=0 --set GFS_VAR_PAIR_BLOCK=1 $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
