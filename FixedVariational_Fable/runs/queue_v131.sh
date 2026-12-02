#!/bin/bash
# build2d/v131 (local ticks with gravity and prescribed cells): KH 128 check (must equal v130 with the same threads), 2D Noh, RT
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
IC=$PWD/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat
(TEST=khi IC0=$IC TARGETS=2.3125 CORES=13-15 VER=v131 TAG=_chk_r3 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BLOCK_REGION=3" bash runs/chain_PAPER.sh
 bash runs/noh2d_run.sh v131 lt 13-18 --set GFS_VAR_BLOCK_REGION=3 > runs/noh2d_v131_lt.score 2>&1; echo noh done) &
(NAME=rt_lt TEST=rt IC0=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalRT_20261118_v1/ic_fixed_mass/initial.dat TARGETS="0.25 0.5 0.75 1.0 1.25 1.5 1.75 2.0 2.25 2.5 2.75 3.0 3.25 3.5 3.75 4.0" CORES=19-24 VER=v131 EXTRA="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_MATERIAL_DT=0.00025 --set GFS_VAR_OWNERSHIP_WALL=0 --set GFS_VAR_GRAVITY_WALL_LEVERAGE=0 --set GFS_VAR_BLOCK_REGION=3" bash runs/chain_BK.sh; echo rt done) &
wait; echo done
