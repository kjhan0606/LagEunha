#!/bin/bash
# v122 (local ticks restored): 100 steps of the inviscid KH from t=2.3 on one core: v121 and v122 without the patch (must agree), v122 with the patch.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=29 VER=v121 TAG=_chk121 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=0" bash runs/chain_PAPER.sh
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=29 VER=v122 TAG=_chk_r0 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=0" bash runs/chain_PAPER.sh
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=29 VER=v122 TAG=_chk_r8 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=8" bash runs/chain_PAPER.sh
echo done
