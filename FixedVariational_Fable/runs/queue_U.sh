#!/bin/bash
# final configuration with another sweep count: M=4 CORES=1-6
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0"
VER=v50 MS=$M TAG=_H0 EXTRA="$X" CORES=$CORES runs/chain_M.sh
VER=v50 MS=$M TAG=_H0 EXTRA="$X" CORES=$CORES runs/chain_N.sh
