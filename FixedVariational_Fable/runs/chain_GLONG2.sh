#!/bin/bash
# Gresho, final configuration, continued from the t=0.6 state in segments of 0.6 (window limit of the host):
#   CORES=25-30 VER=v59 TARGETS="1.2 1.8 2.4 3.0"
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
ic=${IC0:-$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v51_local8_H0_t03.out').read().strip().splitlines()[-1])['output'])")}
for t in ${TARGETS:-1.2 1.8 2.4 3.0}; do
  o=gresho2d_${VER:-v59}_final${TAG:-}_long_t$t
  python3 src2d/run2d.py --env src2d/env/gresho.json --ic $ic --tstop $t --params runs/gresho2d_v13_NABS2/params.dat --exe build2d/${VER:-v59}/native.exe --lib build2d/${VER:-v59}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES --dump-dt 0.3 $B $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
