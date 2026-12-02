#!/bin/bash
# Block-step KDK prototype (build v71, GFS_VAR_BLOCK_KDK=L): final configuration from a checkpoint.
#   bk_test.sh <name> <kh|gresho|kepler|sedov> <checkpoint> <tstop> <cores> [extra --set ... / --dump-dt ...]
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
name=$1;test=$2;ic=$3;t=$4;cores=$5;shift 5
case $test in
 kh) A="--env src2d/env/kh.json --params runs/kh2d_v42_nb_fit_chord_pz/params.dat";;
 gresho) A="--env src2d/env/gresho.json --params runs/gresho2d_v13_NABS2/params.dat";;
 kepler) A="--env src2d/env/kepler.json --params runs/kepler_ic/annulus_v2/params.dat";;
 sedov) A="--env src2d/env/sedov2d.json";;
 rt) A="--env src2d/env/rt.json --params /gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalRT_20261118_v1/ic_fixed_mass/params.dat --set GFS_VAR_GRAVITY_AT_GENERATOR=1";;
esac
python3 src2d/run2d.py $A --ic $ic --tstop $t --exe build2d/${VER:-v71}/native.exe --lib build2d/${VER:-v71}/libpressure_variational.so --nice 10 --out runs/bk_$name --cores $cores $B "$@" > runs/local-bk_$name.out 2>&1
tail -c 250 runs/local-bk_$name.out
