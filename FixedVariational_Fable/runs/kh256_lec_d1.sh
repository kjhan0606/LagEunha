#!/bin/bash
# KH 256 drho=1 (the manuscript run) continued from t=4.0 to 10.0 with build2d/v168 on local cores 1-8,13-20
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
ic=$(python3 -c "import json;print(json.loads(open('runs/local-he_kh256_re1e5_t4.0.out').read().strip().splitlines()[-1])['output'])")
for t in 4.5 5.0 5.5 6.0 6.5 7.0 7.5 8.0 8.5 9.0 9.5 10.0; do
  o=he_kh256_re1e5_t$t
  if grep -q '"rc": 0' runs/local-$o.out 2>/dev/null; then ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])");continue;fi
  rm -rf runs/$o
  python3 src2d/run2d.py --env runs/kg_kh256_re1e5_t3.0/environment.json --ic $ic --params runs/kg_kh256_re1e5_t3.0/params.dat --tstop $t --exe build2d/v169/native.exe --lib build2d/v169/libpressure_variational.so --nice 10 --out runs/$o --cores 1-8,13-20 > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || { echo "[$(date '+%Y-%m-%d %H:%M')] kh256_lec_d1: $o FAILED" >> runs/JOBS.txt; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
  echo "[$(date '+%Y-%m-%d %H:%M')] kh256_lec_d1: $o done" >> runs/JOBS.txt
done
