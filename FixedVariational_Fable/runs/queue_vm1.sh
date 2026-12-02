#!/bin/bash
# Gresho, final candidate with the d/h (volume-matching) factor instead of the chord factor: 0.3 -> 0.6, then long
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v66 MS=8 TAG=_vm1 EXTRA="$X --set GFS_VAR_VOLUME_MATCH=1" CORES=45-50 runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v66_local8_vm1_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=45-50 VER=v66 TAG=_vm1 EXTRA="--set GFS_VAR_VOLUME_MATCH=1" runs/chain_GLONG2.sh
