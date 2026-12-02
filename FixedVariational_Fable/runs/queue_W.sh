#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_AV_ONESIDED=1 --set GFS_VAR_AV_NO_FRACTION=1"
VER=v53 MS=8 TAG=_OSF EXTRA="$X" CORES=31,60-63 runs/chain_M.sh
VER=v53 MS=8 TAG=_OSF EXTRA="$X" CORES=31,60-63 runs/chain_N.sh
