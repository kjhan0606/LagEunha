#!/bin/bash
# v122: patch with 5 rings (the minimum), after the first check queue.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '^done' runs/queue_v122_check.out; do sleep 5; done
TEST=khi IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat TARGETS=2.3125 CORES=29 VER=v122 TAG=_chk_r5 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=5" bash runs/chain_PAPER.sh
echo done
