#!/bin/bash
# Periodic 2D problem from a regular-lattice IC (analysis/ic2d.py), dynamic variational, unified configuration (v113, or BUILD=v114 ...).
#   NAME=yee128 ICDIR=runs/ic_new/yee128 TARGETS="0.5 1.0" CORES=13-18 DT=.000125 [DUMP=.25] [EXTRA=...] bash runs/chain_NEW.sh
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0"
ic=${IC0:-$ICDIR/khout.000001.dat}
for t in $TARGETS; do
  o=${NAME}_var_t$t
  python3 src2d/run2d.py --env src2d/env/gresho.json --ic $ic --params $ICDIR/params.dat --tstop $t --exe build2d/${BUILD:-v113}/native.exe --lib build2d/${BUILD:-v113}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES --dump-dt ${DUMP:-.25} $B --set GFS_MATERIAL_DT=$DT $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
