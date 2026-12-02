#!/bin/bash
# MC-limited prediction in 2D: TAGX=_MC or _MCM, CORES, EXTRA2 (Mach switch)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
X="--set GFS_VAR_NO_CFL_RETRY=1 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_AV_NATIVE_FLOOR=0 --set GFS_VAR_AV_STRAIN_SWITCH=0 --set GFS_VAR_AV_MC=1 $EXTRA2"
VER=v56 MS=8 TAG=$TAGX EXTRA="$X" CORES=$CORES runs/chain_M.sh
VER=v56 MS=8 TAG=$TAGX EXTRA="$X" CORES=$CORES runs/chain_N.sh
