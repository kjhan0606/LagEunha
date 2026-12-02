#!/bin/bash
# KH 256 with the default, continued in the background: after runs/diagkh_c (default, t=2.5 -> 2.75) ends, chain 3.0 / 3.5 / 4.0 on cores 21-28
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
until grep -q '"rc"' runs/local-diagkh_c.out 2>/dev/null; do sleep 120; done
grep -q '"rc": 0' runs/local-diagkh_c.out || { echo "[$(date '+%Y-%m-%d %H:%M')] kh256_continue: diagkh_c failed, chain not started" >> runs/JOBS.txt; exit 1; }
ic=$(python3 -c "import json;print(json.loads(open('runs/local-diagkh_c.out').read().strip().splitlines()[-1])['output'])")
for t in 3.0 3.5 4.0; do
  o=kg_kh256_re1e5_cont_t$t
  python3 src2d/run2d.py --env runs/kg_kh256_re1e5_t3.0/environment.json --ic $ic --params runs/kg_kh256_re1e5_t3.0/params.dat --tstop $t --exe build2d/v159/native.exe --lib build2d/v159/libpressure_variational.so --nice 10 --out runs/$o --cores 21-28 > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || { echo "[$(date '+%Y-%m-%d %H:%M')] kh256_continue: $o failed (see its log)" >> runs/JOBS.txt; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
echo "[$(date '+%Y-%m-%d %H:%M')] kh256_continue: KH 256 default reached t=4.0 (runs/kg_kh256_re1e5_cont_t*)" >> runs/JOBS.txt
