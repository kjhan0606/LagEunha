#!/bin/bash
# Gresho: final candidate + dominant-pair block relaxation (GFS_VAR_PAIR_BLOCK=1): 0.3 -> 0.6, then long.  ARGS: cores tag extra
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
C=${1:-1-6};T=${2:-_pb};E=${3:-}
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v69 MS=8 TAG=$T EXTRA="$X --set GFS_VAR_PAIR_BLOCK=1 $E" CORES=$C runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v69_local8${T}_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=$C VER=v69 TAG=$T EXTRA="--set GFS_VAR_PAIR_BLOCK=1 $E" runs/chain_GLONG2.sh
