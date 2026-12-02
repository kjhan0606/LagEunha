#!/bin/bash
# KH Re=1e5 at 256x512 (131,072 cells), dynamic variational, unified configuration (VER, default v113; TAG, EXTRA), restartable segments.
#   TARGETS="0.5 1.0 ..." CORES=1-6,13-18,25-28 [IC0=<checkpoint>] bash runs/chain_KH256.sh
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_MATERIAL_DT=${DTCAP:-.0000625}"
R=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1
ic=${IC0:-$R/kh_re1e5_approved_20261109_v1/n256_ada/khout.000001.dat}
for t in $TARGETS; do
  o=kh2d_${VER:-v113}_n256_re1e5${TAG:-_u}_t$t
  python3 src2d/run2d.py --env src2d/env/kh.json --ic $ic --params runs/kh256_setup/params.dat --tstop $t --exe build2d/${VER:-v113}/native.exe --lib build2d/${VER:-v113}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
