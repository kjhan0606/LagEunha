#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/scaling221; V=build2d/v221
one(){ o=$R/prof_$1_n$5; [ -d $o ] && return
  bash analysis/sample_threads.sh $o $R/stacks_$1_n$5.txt 0.3 &
  python3 src2d/run2d.py --env $2/environment.json --ic $3 --params $2/params.dat --tstop $4 --exe $V/native.exe --lib $V/libpressure_variational.so \
      --nice 10 --out $o --cores 41-$((40+$5)) --set OMP_NUM_THREADS=$5 > $R/local_prof_$1_n$5.out 2>&1
  wait; echo "prof $1 n=$5 $(date +%T)" >> $R/progress.txt; }
one cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022 16
one cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022 1
one sedov runs/b6_sedov2d_t0.1 $(python3 -c "import json;print(json.load(open('runs/b6_sedov2d_t0.1/launch.json'))['ic'])") 0.1 16
one noh runs/b6_noh_t0.6 runs/noh2d_ic/rp09/khout.000001.dat 0.6 16
one khi runs/b6_khi_t2.1 runs/b6_khi_t1.725/khout.003243.dat 1.765 16
echo profdone >> $R/progress.txt
