#!/bin/bash
# v232: failure injections and forced migrations with patches across ranks (4 ranks x 4 threads, KH 256x512 Re 1e5)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/nrank226; ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ local o=$R/$1; shift; [ -d $o ] && return; local s=$(date +%s.%N)
  python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
    --exe build2d/v232/native.exe --lib build2d/v232/libpressure_variational.so --nice 10 --out $o --cores 41-56 --ranks 4 --set OMP_NUM_THREADS=4 --set GFS_VAR_DIST=1 "$@" > $R/local_$(basename $o).out 2>&1
  local e=$(date +%s.%N); echo "$(basename $o) wall $(python3 -c "print(round($e-$s,1))") s accept lines $(grep -c VAR_PRESSURE_ACCEPT $o/log) ok $(grep -c '"rc": 0' $R/local_$(basename $o).out) retries $(grep -c VAR_PRESSURE_RETRY $o/log)" >> $R/fail232.txt; }
run f_patch --set GFS_VAR_DIST_FAIL_PATCH=1,3
run f_dye --set GFS_VAR_DIST_FAIL_DYE=2,4
run f_eval --set GFS_VAR_DIST_FAIL_TEST=3,6
run f_d05 --set GFS_VAR_DIST_KEEP=0.05
echo done >> $R/fail232.txt
