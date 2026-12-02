#!/bin/bash
# robust-fraction variants in 2D: TAGS "LR" (leave-one-out deficit) and "OR" (one-sided deficit)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_AV_ROBUST_FRACTION=1"
VER=v54 MS=8 TAG=_LR EXTRA="$X" CORES=31,60-63 runs/chain_M.sh
VER=v54 MS=8 TAG=_OR EXTRA="$X --set GFS_VAR_AV_ONESIDED=1" CORES=31,60-63 runs/chain_M.sh
VER=v54 MS=8 TAG=_LR EXTRA="$X" CORES=31,60-63 runs/chain_N.sh
VER=v54 MS=8 TAG=_OR EXTRA="$X --set GFS_VAR_AV_ONESIDED=1" CORES=31,60-63 runs/chain_N.sh
