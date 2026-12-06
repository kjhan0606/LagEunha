#!/bin/bash
# main-thread line samples of v222 at 16 threads (cores 41-56), longer runs; one case at a time
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/scaling221; V=${VER:-build2d/v222}; P=${TAGP:-m16}; N=${NT:-16}
one(){ o=$R/${P}_$1; [ -d $o ] && return
  bash analysis/sample_threads_lines.sh $o $R/${P}_$1.txt 0.04 &
  python3 src2d/run2d.py --env $2/environment.json --ic $3 --params $2/params.dat --tstop $4 --exe $V/native.exe --lib $V/libpressure_variational.so \
      --nice 10 --out $o --cores 41-$((40+N)) --set OMP_NUM_THREADS=$N > $R/local_${P}_$1.out 2>&1
  wait; echo "$P $1 $(date +%T)" >> $R/progress.txt; }
one cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022
one khi runs/b6_khi_t2.1 runs/b6_khi_t1.725/khout.003243.dat 1.765
one sedov runs/b6_sedov2d_t0.1 $(python3 -c "import json;print(json.load(open('runs/b6_sedov2d_t0.1/launch.json'))['ic'])") 0.1
one noh runs/b6_noh_t0.6 runs/noh2d_ic/rp09/khout.000001.dat 0.6
echo ${P}done >> $R/progress.txt
