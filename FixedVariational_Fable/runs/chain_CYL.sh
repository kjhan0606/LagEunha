#!/bin/bash
# 2D Mach-3 flow past a fixed solid cylinder (800x160, 126,696 cells), final configuration, restartable segments:
#   TARGETS="0.02 0.25 0.5" CORES=7-12 VER=v51 TAG=_probe EXTRA="--set KEY=VAL"
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
A=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalCylinderNoBox_20261119_v1/initial
ic=${IC:-$A/cylmat.000002.dat}
for t in ${TARGETS:-0.02}; do
  o=cyl2d_${VER:-v51}_final${TAG:-}_t$t
  python3 src2d/run2d.py --env src2d/env/cyl.json --ic $ic --params $A/params.dat --tstop $t --exe build2d/${VER:-v51}/native.exe --lib build2d/${VER:-v51}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
