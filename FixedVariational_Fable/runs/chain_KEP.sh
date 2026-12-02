#!/bin/bash
# 2D Kepler disc (annulus evolved between analytic-orbit regions), final configuration, restartable segments:
#   TARGETS="0.01 6.283185307179586" CORES=38-50 VER=v59 TAG=_probe EXTRA="--set KEY=VAL" DUMP=1.5707963267948966
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
A=runs/kepler_ic/${ICDIR:-annulus_v2}
ic=${IC:-$A/khout.000001.dat}
for t in ${TARGETS:-0.01}; do
  o=kep2d_${VER:-v59}_final${TAG:-}_t$t
  python3 src2d/run2d.py --env src2d/env/kepler.json --ic $ic --params $A/params.dat --tstop $t --exe build2d/${VER:-v59}/native.exe --lib build2d/${VER:-v59}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES --dump-dt ${DUMP:-1.5707963267948966} $B $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
