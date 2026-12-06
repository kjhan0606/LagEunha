#!/bin/bash
# MPI 4.2 stage 0 (v219): single-rank and dist results bitwise equal to v218; injected local failures do not hang.
# KH 256x512 Re 1e5 with dye, t=7.5 -> 7.502, cores 73-88 (physical 9-24), 15-minute limit per run.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/stage0; ic=$PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat
run(){ local tag=$1 b=$2; shift 2; local s=$(date +%s)
 timeout --kill-after=30 900 python3 src2d/run2d.py --env runs/lec_d1_n256r_t8/environment.json --ic $ic --params runs/lec_d1_n256r_t8/params.dat --tstop 7.502 \
  --exe build2d/$b/native.exe --lib build2d/$b/libpressure_variational.so --nice 10 --out $R/$tag --cores 73-88 "$@" > $R/local_$tag.out 2>&1; local rc=$?
 echo "$tag $b rc $rc wall $(( $(date +%s)-s )) s okjson $(grep -c '"rc": 0' $R/local_$tag.out) injected $(grep -c 'injected failure' $R/$tag/log 2>/dev/null) retries $(grep -c 'BLOCK_KDK_FAIL\] t=' $R/$tag/log 2>/dev/null)" >> $R/results.txt; }
: > $R/results.txt
D4="--ranks 4 --set OMP_NUM_THREADS=4 --set GFS_VAR_DIST=1"
run S1_v218 v218 --set OMP_NUM_THREADS=16
run S1_v219 v219 --set OMP_NUM_THREADS=16
run S2_v218 v218 $D4 --set GFS_VAR_BLOCK_PAIR=1
run S2_v219 v219 $D4 --set GFS_VAR_BLOCK_PAIR=1
run S5_v218 v218 $D4
run S5_v219 v219 $D4
run S3_patch v219 $D4 --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_DIST_FAIL_PATCH=1,3
run S4_dye v219 $D4 --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_DIST_FAIL_DYE=2,4
run S6_eval v219 $D4 --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_DIST_FAIL_TEST=3,6
echo done >> $R/results.txt
