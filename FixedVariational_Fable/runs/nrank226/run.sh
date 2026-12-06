#!/bin/bash
# MPI rank scaling on one node: ranks x threads = 16 (cores 41-56), KH 256x512 Re 1e5, t=7.5 -> 7.502, default patches
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/nrank226; V=build2d/${VER:-v226}; ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ local o=$R/$1; shift; [ -d $o ] && return; local s=$(date +%s.%N)
  python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
    --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out $o "$@" > $R/local_$(basename $o).out 2>&1
  local e=$(date +%s.%N); echo "$(basename $o) wall $(python3 -c "print(round($e-$s,1))") s accept lines $(grep -c VAR_PRESSURE_ACCEPT $o/log) ok $(grep -c '"rc": 0' $R/local_$(basename $o).out)" >> $R/results.txt; }
run t16 --cores 41-56 --set OMP_NUM_THREADS=16
run r2x8 --cores 41-56 --ranks 2 --set OMP_NUM_THREADS=8 --set GFS_VAR_DIST=1
run r4x4 --cores 41-56 --ranks 4 --set OMP_NUM_THREADS=4 --set GFS_VAR_DIST=1
run r8x2 --cores 41-56 --ranks 8 --set OMP_NUM_THREADS=2 --set GFS_VAR_DIST=1
run r16x1 --cores 41-56 --ranks 16 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1
run t8 --cores 41-48 --set OMP_NUM_THREADS=8
run t4 --cores 41-44 --set OMP_NUM_THREADS=4
run t2 --cores 41-42 --set OMP_NUM_THREADS=2
run t1 --cores 41 --set OMP_NUM_THREADS=1
run r2x1 --cores 41-42 --ranks 2 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1
run r4x1 --cores 41-44 --ranks 4 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1
run r8x1 --cores 41-48 --ranks 8 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1
echo done >> $R/results.txt
