#!/bin/bash
# v222 against v221 on the first segment of nine families and on the Re 20 cylinder (login cores 41-56, one run at a time)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
CORES=41-56; R=runs/id226; : > $R/results.txt
one(){ local f=$1 T=$2; local seg=$(python3 -c "
import glob,json
d=[(json.load(open(p+'/launch.json'))['tstop'],p) for p in glob.glob('runs/al_${f}_t*') if p.split('_t')[-1][0] in '0123456789.']
d.sort(); print(d[0][1])"); local ic=$(python3 -c "import json;print(json.load(open('$seg/launch.json'))['ic'])")
 for B in v221 ${NEW:-v226}; do [ -d $R/${f}_$B ] && continue; python3 src2d/run2d.py --env $seg/environment.json --ic $ic --params $seg/params.dat --tstop $T --exe build2d/$B/native.exe --lib build2d/$B/libpressure_variational.so --nice 10 --out $R/${f}_$B --cores $CORES --dump-dt 1000 --set OMP_NUM_THREADS=16 > $R/local_${f}_$B.out 2>&1
  echo "$f $B ok $(grep -c '"rc": 0' $R/local_${f}_$B.out) $(date +%T)" >> $R/results.txt; done; }
one cyl 0.02; one kepler 0.05; one khi 0.05; one noh 0.05; one rp3 0.004; one gresho 0.05; one rp12 0.005; one rt 0.02; one sedov2d 0.01
cy(){ [ -d $R/re20_$1 ] && return; python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.002 --exe build2d/$1/native.exe --lib build2d/$1/libpressure_variational.so --nice 10 --out $R/re20_$1 --cores $CORES --dump-dt 1000 --set OMP_NUM_THREADS=16 > $R/local_re20_$1.out 2>&1; echo "re20 $1 ok $(grep -c '"rc": 0' $R/local_re20_$1.out) $(date +%T)" >> $R/results.txt; }
cy v221; cy ${NEW:-v226}
echo done >> $R/results.txt
# thread scaling of the new build (same cases as runs/scaling221/run.sh)
R=runs/scaling221; V=build2d/${NEW:-v226}; T=${NEW:-v226}
one2(){ for n in 16 8 4 2 1; do o=$R/${T}_$1_n$n; [ -d $o ] && continue
    python3 src2d/run2d.py --env $2/environment.json --ic $3 --params $2/params.dat --tstop $4 --exe $V/native.exe --lib $V/libpressure_variational.so \
      --nice 10 --out $o --cores 41-$((40+n)) --set OMP_NUM_THREADS=$n > $R/local_${T}_$1_n$n.out 2>&1; done; }
one2 cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022
one2 noh runs/b6_noh_t0.6 runs/noh2d_ic/rp09/khout.000001.dat 0.6
one2 sedov runs/b6_sedov2d_t0.1 $(python3 -c "import json;print(json.load(open('runs/b6_sedov2d_t0.1/launch.json'))['ic'])") 0.1
one2 khi runs/b6_khi_t2.1 runs/b6_khi_t1.725/khout.003243.dat 1.735
echo scalingdone >> runs/id226/results.txt
