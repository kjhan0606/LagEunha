#!/bin/bash
# Re-run a finished family of restartable 2D segments (runs/<FAM>_t*) with another build and extra switches, same environment
# (each segment's environment.json and params.dat), same targets. FAM=final_cyl NEW=kg_cyl VER=v158 EXTRA="--set K=V" CORES=<list>
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
segs=$(python3 -c "
import glob,json
d=[(json.load(open(p+'/launch.json'))['tstop'],p) for p in glob.glob('runs/${FAM}_t*') if p.split('_t')[-1][0] in '0123456789.']
print(' '.join(p for t,p in sorted(d)))")
ic=$(python3 -c "import json;print(json.load(open('$(echo $segs | cut -d' ' -f1)/launch.json'))['ic'])")
for s in $segs; do
  t=$(python3 -c "import json;print(repr(json.load(open('$s/launch.json'))['tstop']))"); o=${NEW}_t${s##*_t}
  python3 src2d/run2d.py --env $s/environment.json --ic $ic --params $s/params.dat --tstop $t --exe build2d/$VER/native.exe --lib build2d/$VER/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || { echo "$o failed"; exit 1; }
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
  echo "$o done"
done
