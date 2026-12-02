#!/bin/bash
# v126: switch off must equal v121; switch on K=5 (inviscid KH 128, 100 steps, one core)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=28 VER=v126 TAG=_chk_r0 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=0" bash runs/chain_PAPER.sh
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=28 VER=v126 TAG=_chk_r5 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=5" bash runs/chain_PAPER.sh
echo done
