#!/bin/bash
# A/B of the slow-part rule: (1) 3D KH 1.25 -> 1.30 with the slow part forced, after the default local KH run has freed its cores;
# (2) 2D v133 on the inviscid KH 128 check (K=3) after the split local KH run has freed cores 59-63.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1 GFS_VAR_METRIC_SPLIT=2 GFS_VAR_AV_SQUEEZE=2 GFS_VAR_BLOCK_KDK=6 GFS_VAR_BLOCK_REGION=3"
( until grep -q 'wrote snap_000030' kh3d_cd56_def_local/log-local; do sleep 20; done; sleep 30
  bash local3d_run.sh kh3d_cd59_ab_slow 25-28,38,39 6 $E GFS_VAR_BLOCK_SLOW=1; echo 3d slow done ) &
( until grep -q 'wrote snap_000030' kh3d_cd56_sq2ms_local/log-local; do sleep 20; done; sleep 30; cd ..
  IC=$PWD/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat; U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0"
  TEST=khi IC0=$IC TARGETS=2.3125 CORES=59-61 VER=v133 TAG=_chk_r3 EXTRA="$U --set GFS_VAR_BLOCK_REGION=3" bash runs/chain_PAPER.sh
  TEST=khi IC0=$IC TARGETS=2.3125 CORES=59-61 VER=v133 TAG=_chk_r3slow EXTRA="$U --set GFS_VAR_BLOCK_REGION=3 --set GFS_VAR_BLOCK_SLOW=1" bash runs/chain_PAPER.sh
  TEST=khi IC0=$IC TARGETS=2.3125 CORES=59-61 VER=v133 TAG=_chk_r0 EXTRA="$U --set GFS_VAR_BLOCK_REGION=0" bash runs/chain_PAPER.sh
  echo 2d done ) &
wait; echo done
