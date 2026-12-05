#!/bin/bash
# Identity of the adopted 2D build v197 and the candidate v218 on the first segment of each of the nine regression
# families (environment / params / IC of runs/al_<family>_t<first>), short horizon, 8 threads, two lanes of 8 cores.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/id218
one(){ local f=$1 T=$2 C=$3; local seg=$(python3 -c "
import glob,json
d=[(json.load(open(p+'/launch.json'))['tstop'],p) for p in glob.glob('runs/al_${f}_t*') if p.split('_t')[-1][0] in '0123456789.']
d.sort(); print(d[0][1])"); local ic=$(python3 -c "import json;print(json.load(open('$seg/launch.json'))['ic'])")
 for B in v197 v218; do local s=$(date +%s)
  python3 src2d/run2d.py --env $seg/environment.json --ic $ic --params $seg/params.dat --tstop $T --exe build2d/$B/native.exe --lib build2d/$B/libpressure_variational.so \
   --nice 10 --out $R/${f}_$B --cores $C --dump-dt 1000 --set OMP_NUM_THREADS=8 > $R/local_${f}_$B.out 2>&1
  echo "$f $B rc $(grep -c '"rc": 0' $R/local_${f}_$B.out) wall $(( $(date +%s)-s )) s" >> $R/results.txt
 done; }
lane1(){ one cyl 0.02 105-112; one kepler 0.05 105-112; one khi 0.05 105-112; one noh 0.05 105-112; one rp3 0.004 105-112; echo lane1 done >> $R/results.txt; }
lane2(){ one gresho 0.05 113-120; one rp12 0.005 113-120; one rt 0.02 113-120; one sedov2d 0.01 113-120; echo lane2 done >> $R/results.txt; }
: > $R/results.txt
lane1 & lane2 & wait
echo done >> $R/results.txt
