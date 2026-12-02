#!/bin/bash
# KH 256 with the HEAT_EXACT default (build2d/v161): from runs/diagkh_heat (t=3.0) chain 3.5 / 4.0 on cores 1-8,13-20
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
ic=runs/diagkh_heat/khout.010145.dat
for t in 3.5 4.0; do
  o=he_kh256_re1e5_t$t
  python3 src2d/run2d.py --env runs/kg_kh256_re1e5_t3.0/environment.json --ic $ic --params runs/kg_kh256_re1e5_t3.0/params.dat --tstop $t --exe build2d/v161/native.exe --lib build2d/v161/libpressure_variational.so --nice 10 --out runs/$o --cores 1-8,13-20 > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || { echo "[$(date '+%Y-%m-%d %H:%M')] kh256_he_continue: $o failed (see its log)" >> runs/JOBS.txt; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
  echo "[$(date '+%Y-%m-%d %H:%M')] kh256_he_continue: $o done" >> runs/JOBS.txt
done
