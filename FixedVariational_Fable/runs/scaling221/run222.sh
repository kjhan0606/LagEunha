#!/bin/bash
# v222 (incidence lists without the reverse-face condition): same cases as run.sh, 16 and 1 threads; identity against v221
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
R=runs/scaling221; V=build2d/v222
one(){ # name envdir ic tstop
  for n in 16 8 4 2 1; do
    o=$R/v222_$1_n$n; [ -d $o ] && continue
    python3 src2d/run2d.py --env $2/environment.json --ic $3 --params $2/params.dat --tstop $4 --exe $V/native.exe --lib $V/libpressure_variational.so \
      --nice 10 --out $o --cores 41-$((40+n)) --set OMP_NUM_THREADS=$n > $R/local_v222_$1_n$n.out 2>&1
    echo "v222 $1 n=$n $(grep -c '"rc": 0' $R/local_v222_$1_n$n.out) $(date +%T)" >> $R/progress.txt
  done; }
one cyl runs/b6_cyl_t3.25205 runs/b6_cyl_t3.002/cylmat.000652.dat 3.022
one noh runs/b6_noh_t0.6 runs/noh2d_ic/rp09/khout.000001.dat 0.6
one sedov runs/b6_sedov2d_t0.1 $(python3 -c "import json;print(json.load(open('runs/b6_sedov2d_t0.1/launch.json'))['ic'])") 0.1
one khi runs/b6_khi_t2.1 runs/b6_khi_t1.725/khout.003243.dat 1.735
echo v222done >> $R/progress.txt
