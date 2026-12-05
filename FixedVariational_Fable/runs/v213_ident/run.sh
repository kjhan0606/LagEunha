#!/bin/bash
# v213 (parallel patch geometry + contact skip) against v212: same restart, physical fields must be identical.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/v213_ident
IC="--env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat"
FSET="--set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300 --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_BLOCK_KDK=8"
one(){ local tag=$1 b=$2 ts=$3; shift 3; local s=$(date +%s.%N)
 python3 src2d/run2d.py $IC --tstop $ts --exe build2d/$b/native.exe --lib build2d/$b/libpressure_variational.so --out $R/$tag --cores 57-72 --dump-dt 1 "$@" > $R/$tag.out 2>&1
 echo "$tag $b rc $? wall $(echo "$(date +%s.%N)-$s" | bc) s" >> $R/results.txt; }
one F212 v212 10.002 $FSET
one F213 v213 10.002 $FSET
one A212 v212 10.003
one A213 v213 10.003
echo done >> $R/results.txt
