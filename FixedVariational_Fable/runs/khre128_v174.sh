#!/bin/bash
# KH 128x256 drho=1 Re=1e5 (manuscript Fig. 9 initial state) with the adopted default of 2026-12-03 build2d/v174 to t=10, segments of 0.5, cores 80-87
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
ic=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalKH_20261119_v1/initial/initial.dat
s=$(date +%s)
for t in 0.5 1.0 1.5 2.0 2.5 3.0 3.5 4.0 4.5 5.0 5.5 6.0 6.5 7.0 7.5 8.0 8.5 9.0 9.5 10.0; do
  o=khre128_v174_t$t
  if grep -q '"rc": 0' runs/local-$o.out 2>/dev/null; then ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])");continue;fi
  python3 src2d/run2d.py --env runs/khre128_v169_env/environment.json --ic $ic --params runs/khre128_v169_env/params.dat --tstop $t --exe build2d/v174/native.exe --lib build2d/v174/libpressure_variational.so --nice 10 --out runs/$o --cores 80-87 > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || { echo "[$(date '+%Y-%m-%d %H:%M')] khre128_v174: $o FAILED" >> runs/JOBS.txt; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
echo "[$(date '+%Y-%m-%d %H:%M')] khre128_v174: done to t=10, wall $(( $(date +%s)-s )) s" >> runs/JOBS.txt
