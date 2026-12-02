#!/bin/bash
# Gresho: final candidate + material volume matching whose target also takes the acoustic slip flux (v76): 0.3 -> 0.6, then long
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
C=${1:-43,44,63}
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v76 MS=8 TAG=_vmatslip EXTRA="$X --set GFS_VAR_VOLUME_MATERIAL=8 --set GFS_VAR_VOLUME_MATERIAL_SLIP=1" CORES=$C runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v76_local8_vmatslip_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=$C VER=v76 TAG=_vmatslip EXTRA="--set GFS_VAR_VOLUME_MATERIAL=8 --set GFS_VAR_VOLUME_MATERIAL_SLIP=1" runs/chain_GLONG2.sh
