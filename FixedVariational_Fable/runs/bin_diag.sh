#!/bin/bash
# Block-step bin diagnostic (build v70, GFS_VAR_BIN_DIAG): a few steps from an existing checkpoint.
#   bin_diag.sh <name> <kh|gresho|kepler|cyl> <checkpoint> <interval> <step cap> [extra --set ...]
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
B="--set GFS_VAR_AV_SYMMETRIC=1 --set GFS_VAR_FACE_BOUND_HESSIAN=1 --set GFS_VAR_AV_BOUND_IMPEDANCE=1 --set GFS_VAR_CONTACT_DISCRETE=1 --set GFS_VAR_AV_PAIR_SIGNAL=1 --set GFS_VAR_AV_IMPEDANCE_SPLIT=1 --set GFS_VAR_AV_FIT=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_VOLUME_MATCH=2 --set GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 --set GFS_VAR_OWNERSHIP_SCALE=1e9 --set GFS_VAR_WEIGHT_LOCAL=8 --set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1"
R=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research
name=$1;test=$2;ic=$3;dt=$4;cap=$5;shift 5
case $test in
 kh) A="--env src2d/env/kh.json --params runs/kh2d_v42_nb_fit_chord_pz/params.dat";;
 gresho) A="--env src2d/env/gresho.json --params runs/gresho2d_v13_NABS2/params.dat";;
 kepler) A="--env src2d/env/kepler.json --params runs/kepler_ic/annulus_v2/params.dat";;
 cyl) A="--env src2d/env/cyl.json --params $R/OriginalPVVariationalCylinderNoBox_20261119_v1/initial/params.dat";;
esac
t=$(/home/kjhan/miniconda3/bin/python3 -c "
import struct,sys
f=open('$ic','rb');f.seek(-52,2);print(repr(struct.unpack('<d',f.read(8))[0]+$dt))")
rm -rf runs/bin_$name
python3 src2d/run2d.py $A --ic $ic --tstop $t --exe build2d/v70/native.exe --lib build2d/v70/libpressure_variational.so --nice 10 --out runs/bin_$name --cores ${CORES:-43,44} $B --set GFS_VAR_BIN_DIAG=$cap --set GFS_VAR_BIN_DIAG_EVERY=1 "$@" > runs/local-bin_$name.out 2>&1
echo "== $name: $(grep -a VAR_PRESSURE_ACCEPT runs/bin_$name/log | tail -1 | awk '{print $2,$3}')"
grep -a "BIN2D" runs/bin_$name/log | tail -1
