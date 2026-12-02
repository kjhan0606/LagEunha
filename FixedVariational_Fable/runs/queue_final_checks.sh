#!/bin/bash
# checks of the newest builds: 1D p28 (core 29), 2D v130 (cores 18-20), 3D cd58a (cores 21-23)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
( cd runs1d
OPT="GFS_VAR_AV_SYMMETRIC=1 GFS_VAR_AV_BOUND_IMPEDANCE=1 GFS_VAR_FACE_BOUND_HESSIAN=1 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_AV_FIT=1 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_NO_CFL_RETRY=1 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_WALL_APPROACH=0 "
rm -rf A_P28OFF A_P28_L6K3
taskset -c 29 python3 run_suite_c29.py A_P28OFF ../src1d/build/p28 $OPT GFS_VAR_BLOCK_KDK=0 > A_P28OFF.out 2>&1
taskset -c 29 python3 run_suite_c29.py A_P28_L6K3 ../src1d/build/p28 $OPT GFS_VAR_BLOCK_KDK=6 GFS_VAR_BLOCK_REGION=3 > A_P28_L6K3.out 2>&1
echo 1d done ) &
( IC=$PWD/runs/khi2d_v110_paper_inviscid_u_t2.3/khout.000801.dat; U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0"
TEST=khi IC0=$IC TARGETS=2.3125 CORES=18-20 VER=v130 TAG=_chk_r0 EXTRA="$U --set GFS_VAR_BLOCK_REGION=0" bash runs/chain_PAPER.sh
TEST=khi IC0=$IC TARGETS=2.3125 CORES=18-20 VER=v130 TAG=_chk_r3 EXTRA="$U --set GFS_VAR_BLOCK_REGION=3" bash runs/chain_PAPER.sh
echo 2d done ) &
( cd runs
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
d=chk58_sound16_off; rm -rf $d; mkdir $d; cp sound3d_n16_var/ic.l3d sound3d_n16_var/params.dat $d/; cp ../build/solver_cd58a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256); bash local3d_run.sh $d 21 1 $E GFS_VAR_BLOCK_KDK=0
d=sedov3d_cd58_local; rm -rf $d; mkdir $d; cp sedov3d_cd48_close/ic.l3d $d/; sed 's/^define Hydro3D t_end .*/define Hydro3D t_end       = 0.002/' sedov3d_cd48_close/params.dat > $d/params.dat; cp ../build/solver_cd58a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256); printf 'project: LagForce FixedVariational\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: 3D Sedov to t=0.002 with local ticks, solver_cd58a\nDO_NOT_CANCEL\n' > $d/OWNER.txt
bash local3d_run.sh $d 21-23 3 $E GFS_VAR_BLOCK_KDK=6 GFS_VAR_BLOCK_REGION=3
echo 3d done ) &
wait; echo done
