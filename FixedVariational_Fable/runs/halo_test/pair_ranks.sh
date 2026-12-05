#!/bin/bash
# Do pair-only patches (GFS_VAR_BLOCK_PAIR=1) avoid the patches that straddle ranks (stage 4.1 falls back to the smallest
# bound)? KH 256x512 Re 1e5, t=7.5 -> 7.502, build v218, cores 105-120 (step counts; times not clean: siblings busy).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ s=$(date +%s.%N); python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
  --exe build2d/v218/native.exe --lib build2d/v218/libpressure_variational.so --nice 10 --out runs/halo_test/$1 --cores 105-120 $2 > runs/halo_test/local_$1.out 2>&1
  e=$(date +%s.%N); steps=$(grep -c "VAR_PRESSURE_ACCEPT" runs/halo_test/$1/log); echo "$1 wall $(python3 -c "print(round($e-$s,1))") s, accept lines $steps" >> runs/halo_test/pair_ranks.txt; }
: > runs/halo_test/pair_ranks.txt
run pr_r1 "--set OMP_NUM_THREADS=16 --set GFS_VAR_BLOCK_PAIR=1"
run pr_d4 "--ranks 4 --set OMP_NUM_THREADS=4 --set GFS_VAR_DIST=1 --set GFS_VAR_BLOCK_PAIR=1"
run pr_d16 "--ranks 16 --set OMP_NUM_THREADS=1 --set GFS_VAR_DIST=1 --set GFS_VAR_BLOCK_PAIR=1"
echo done >> runs/halo_test/pair_ranks.txt
echo "[$(date '+%Y-%m-%d %H:%M')] pair_ranks done: $(tr '\n' ';' < runs/halo_test/pair_ranks.txt)" >> runs/JOBS.txt
