#!/bin/bash
# Gresho with the local ownership constraint (v66): 0.3 -> 0.6, then continued to t=3
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v66 MS=8 TAG=_own EXTRA="$X --set GFS_VAR_OWNERSHIP_LOCAL=1" CORES=25-30 runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v66_local8_own_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=25-30 VER=v66 TAG=_own EXTRA="--set GFS_VAR_OWNERSHIP_LOCAL=1" runs/chain_GLONG2.sh
