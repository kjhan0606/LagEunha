#!/bin/bash
# Gresho, final candidate + position-level volume matching (experiment GFS_VAR_VOLUME_PROJECT=8, target = volume at
# the start of each process; valid for this incompressible steady flow): 0.3 -> 0.6, then continued to t=3
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v66 MS=8 TAG=_proj EXTRA="$X --set GFS_VAR_VOLUME_PROJECT=8" CORES=31,38-42 runs/chain_M.sh
ic=$(python3 -c "import json;print(json.loads(open('runs/local-gresho2d_v66_local8_proj_t03.out').read().strip().splitlines()[-1])['output'])")
IC0=$ic TARGETS="1.2 1.8 2.4 3.0" CORES=31,38-42 VER=v66 TAG=_proj EXTRA="--set GFS_VAR_VOLUME_PROJECT=8" runs/chain_GLONG2.sh
