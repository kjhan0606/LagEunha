#!/bin/bash
# Block-step KDK prototype in restartable segments:  NAME=rt_L3 TEST=rt IC0=<checkpoint> TARGETS="2.0 2.25" CORES=19-24 VER=v75 EXTRA="--set ..."
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
ic=$IC0
for t in $TARGETS; do
  rm -rf runs/bk_${NAME}_t$t
  VER=${VER:-v75} runs/bk_test.sh ${NAME}_t$t $TEST $ic $t $CORES $EXTRA > /dev/null 2>&1
  grep -q '"rc": 0' runs/local-bk_${NAME}_t$t.out || exit 1
  ic=$(python3 -c "import json;print(json.loads(open('runs/local-bk_${NAME}_t$t.out').read().strip().splitlines()[-1])['output'])")
done
