#!/bin/bash
# Final candidate continued to the evolution time of the manuscript's Riemann test (restartable segments).
#   TEST=kh|rt IC0=<checkpoint> TARGETS="1.95 2.5" CORES=45-50 VER=v66 TAG= EXTRA=
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
R=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research
case $TEST in
 kh) ENV=src2d/env/kh.json;P=runs/kh2d_v42_nb_fit_chord_pz/params.dat;X="";;
 khi) ENV=src2d/env/kh_inviscid.json;P=runs/kh2d_v42_nb_fit_chord_pz/params.dat;X="";;
 rt) ENV=src2d/env/rt.json;P=$R/OriginalPVVariationalRT_20261118_v1/ic_fixed_mass/params.dat;X="--set GFS_VAR_OWNERSHIP_WALL=1 --set GFS_VAR_GRAVITY_AT_GENERATOR=1";;
 *) exit 2;;
esac
ic=$IC0
for t in $TARGETS; do
  o=${TEST}2d_${VER:-v66}_paper${TAG:-}_t$t
  python3 src2d/run2d.py --env $ENV --ic $ic --params $P --tstop $t --exe build2d/${VER:-v66}/native.exe --lib build2d/${VER:-v66}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $B $X $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
