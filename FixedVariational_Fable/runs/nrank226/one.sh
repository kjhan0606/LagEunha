#!/bin/bash
# one.sh <name> <build> <tstop> [run2d args]: one run of the KH 256x512 Re 1e5 test from t=7.5
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/nrank226; ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat; o=$R/$1; V=build2d/$2; ts=$3; shift 3
[ -d $o ] || python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop $ts \
    --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out $o "$@" > $R/local_$1.out 2>&1
echo "$1 steps $(grep -c VAR_PRESSURE_ACCEPT $o/log) ok $(grep -c '"rc": 0' $R/local_$1.out)"
