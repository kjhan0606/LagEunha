#!/bin/bash
# v228: distributed runner with the block kept across steps. KH 256x512 Re 1e5 t=7.5 -> 7.502, cores 41-56.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/nrank226; ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ local o=$R/$1 V=build2d/$2; shift 2; [ -d $o ] && return; local s=$(date +%s.%N)
  python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
    --exe $V/native.exe --lib $V/libpressure_variational.so --nice 10 --out $o "$@" > $R/local_$(basename $o).out 2>&1
  local e=$(date +%s.%N); echo "$(basename $o) wall $(python3 -c "print(round($e-$s,1))") s accept lines $(grep -c VAR_PRESSURE_ACCEPT $o/log) ok $(grep -c '"rc": 0' $R/local_$(basename $o).out)" >> $R/results229.txt; }
D="--set GFS_VAR_DIST=1"
run m_t16 v229 --cores 41-56 --set OMP_NUM_THREADS=16
run m_r2x8 v229 --cores 41-56 --ranks 2 --set OMP_NUM_THREADS=8 $D
run m_r2x8_off v229 --cores 41-56 --ranks 2 --set OMP_NUM_THREADS=8 $D --set GFS_VAR_DIST_KEEP=0
run m_r2x8_nofsal v229 --cores 41-56 --ranks 2 --set OMP_NUM_THREADS=8 $D --set GFS_VAR_DIST_FSAL=0
run m_r2x8_d05 v229 --cores 41-56 --ranks 2 --set OMP_NUM_THREADS=8 $D --set GFS_VAR_DIST_KEEP=0.05
run m_r4x4 v229 --cores 41-56 --ranks 4 --set OMP_NUM_THREADS=4 $D
run m_r8x2 v229 --cores 41-56 --ranks 8 --set OMP_NUM_THREADS=2 $D
run m_r16x1 v229 --cores 41-56 --ranks 16 --set OMP_NUM_THREADS=1 $D
run m_r2x1 v229 --cores 41-42 --ranks 2 --set OMP_NUM_THREADS=1 $D
run m_r4x1 v229 --cores 41-44 --ranks 4 --set OMP_NUM_THREADS=1 $D
run m_r8x1 v229 --cores 41-48 --ranks 8 --set OMP_NUM_THREADS=1 $D
echo done >> $R/results229.txt
