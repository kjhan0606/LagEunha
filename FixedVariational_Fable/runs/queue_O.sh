#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -aq '"rc"' runs/local-gresho2d_v45_local1_fixw_t03.out 2>/dev/null; do sleep 20; done
VER=v46 MS="4" TAG=_noretry EXTRA="--set GFS_VAR_NO_CFL_RETRY=1" CORES=1-6 runs/chain_N.sh
VER=v46 MS="4" TAG=_noretry EXTRA="--set GFS_VAR_NO_CFL_RETRY=1" CORES=1-6 runs/chain_M.sh
