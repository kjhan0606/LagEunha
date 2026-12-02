#!/bin/bash
# Lecoanet+2016 KH Re=1e5 benchmark chain: runs/lec_<name>_t<T> segments of 0.5 up to TEND with build2d/$BUILD on $CORES.
# usage: lec_chain.sh <name> <ic t=0 file> <params> <tend>   (completed segments are skipped; restart-safe)
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1; cd $R
name=$1; ic=$2; par=$3; tend=$4; B=${BUILD:-v169}
for t in $(python3 -c "print(' '.join('%g'%(0.5*k) for k in range(1,int(round(2*$tend))+1)))"); do
  o=lec_${name}_t$t
  if grep -q '"rc": 0' runs/local-$o.out 2>/dev/null; then ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])");continue;fi
  rm -rf runs/$o
  python3 src2d/run2d.py --env runs/kg_kh256_re1e5_t3.0/environment.json --ic $ic --params $par --tstop $t --exe build2d/$B/native.exe --lib build2d/$B/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES > runs/local-$o.out 2>&1
  if ! grep -q '"rc": 0' runs/local-$o.out; then echo "[$(date '+%Y-%m-%d %H:%M')] lec_chain $name: segment $o FAILED (see its log)" >> runs/JOBS.txt; touch runs/lec_${name}.failed; exit 1; fi
  printf "project: LagForce FixedVariational (Claude session)\npurpose: Lecoanet+2016 KH Re=1e5 benchmark, $name\nDO_NOT_CANCEL\n" > runs/$o/OWNER.txt
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
  echo "[$(date '+%Y-%m-%d %H:%M')] lec_chain $name: $o done" >> runs/JOBS.txt
done
echo $tend > runs/lec_${name}.done
