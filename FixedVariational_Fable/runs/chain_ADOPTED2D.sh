#!/bin/bash
# ADOPTED CONFIGURATION, 2D (runs/ADOPTED_FLAGS.sh): one test in restartable segments.
#   NAME=<prefix> ENVJ=<src2d/env/*.json> IC0=<checkpoint> [PARAMS=<params.dat>] TARGETS="t1 t2 ..." CORES=<list> [DUMP=<dt>] [EXTRA="--set K=V ..."]
# Writes runs/<NAME>_t<target>. Every run directory gets an OWNER.txt from run2d.py.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
source runs/ADOPTED_FLAGS.sh
ic=$IC0
for t in $TARGETS; do
  o=${NAME}_t$t
  python3 src2d/run2d.py --env $ENVJ --ic $ic ${PARAMS:+--params $PARAMS} --tstop $t --exe build2d/${VER:-$ADOPTED_2D}/native.exe --lib build2d/${VER:-$ADOPTED_2D}/libpressure_variational.so --nice 10 --out runs/$o --cores $CORES ${DUMP:+--dump-dt $DUMP} $ADOPTED_2D_SET $EXTRA > runs/local-$o.out 2>&1
  grep -q '"rc": 0' runs/local-$o.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-$o.out').read().strip().splitlines()[-1])['output'])")
done
