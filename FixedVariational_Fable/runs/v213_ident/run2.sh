#!/bin/bash
# v214 (lazy held cells) against v213: Re 20 cylinder (F and A settings) and KH 256 Re 1e5 (local ticks), identical fields.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/v213_ident
until grep -qs "^done" $R/results.txt; do sleep 10; done
IC="--env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat"
KH="--env runs/lec_d1_n256r_t8/environment.json --ic $PWD/runs/lec_d1_n256r_t7.5/khout.008808.dat --params runs/lec_d1_n256r_t8/params.dat"
FSET="--set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300 --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_BLOCK_KDK=8"
one(){ local tag=$1 b=$2 ts=$3 ic=$4; shift 4; local s=$(date +%s.%N)
 python3 src2d/run2d.py $ic --tstop $ts --exe build2d/$b/native.exe --lib build2d/$b/libpressure_variational.so --out $R/$tag --cores 57-72 --dump-dt 1 "$@" > $R/$tag.out 2>&1
 echo "$tag $b rc $? wall $(echo "$(date +%s.%N)-$s" | bc) s" >> $R/results2.txt; }
one F214 v214 10.002 "$IC" $FSET
one A214 v214 10.003 "$IC"
one K213 v213 7.502 "$KH" --set OMP_NUM_THREADS=16
one K214 v214 7.502 "$KH" --set OMP_NUM_THREADS=16
echo done >> $R/results2.txt
