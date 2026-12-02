#!/bin/bash
# Gresho: weights from position-level volume matching (transported material volume) + pressure-jump slip only,
# no rate-based kinematic target: 0.3 -> 0.6, then long.  ARGS: cores sweeps tag
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
C=${1:-1-6};M=${2:-8};T=${3:-_vonly}
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v67 MS=8 TAG=$T EXTRA="$X --set GFS_VAR_VOLUME_MATERIAL=$M --set GFS_VAR_NO_KINEMATIC=1" CORES=$C runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v67_local8${T}_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=$C VER=v67 TAG=$T EXTRA="--set GFS_VAR_VOLUME_MATERIAL=$M --set GFS_VAR_NO_KINEMATIC=1" runs/chain_GLONG2.sh
