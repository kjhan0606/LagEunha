#!/bin/bash
# Clean timing of the distributed runner (v211) against one rank, KH 256x512 Re 1e5, local ticks, t=7.5 -> 7.502 (40 macro steps).
# Run only when cores 41-56 and their hyperthread siblings 105-120 are idle (logical i and i+64 share a physical core).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ s=$(date +%s.%N); python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
  --exe build2d/v211/native.exe --lib build2d/v211/libpressure_variational.so --nice 10 --out runs/halo_test/$1 --cores 41-56 $2 > runs/halo_test/local_$1.out 2>&1
  e=$(date +%s.%N); steps=$(grep -c "VAR_PRESSURE_ACCEPT" runs/halo_test/$1/log); echo "$1 wall $(python3 -c "print(round($e-$s,1))") s, accept lines $steps" >> runs/halo_test/timing_v211.txt; }
: > runs/halo_test/timing_v211.txt
run tm_r1_fsal "--set OMP_NUM_THREADS=16"
run tm_r1_nofsal "--set OMP_NUM_THREADS=16 --set GFS_VAR_BLOCK_FSAL=0"
run tm_d16 "--ranks 16 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1"
run tm_d8 "--ranks 8 --set OMP_NUM_THREADS=2 --set GFS_VAR_DIST=1"
run tm_d4 "--ranks 4 --set OMP_NUM_THREADS=4 --set GFS_VAR_DIST=1"
echo "[$(date '+%Y-%m-%d %H:%M')] timing_v211 done: $(tr '\n' ';' < runs/halo_test/timing_v211.txt)" >> runs/JOBS.txt
