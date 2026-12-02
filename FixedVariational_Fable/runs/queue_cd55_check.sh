#!/bin/bash
# solver_cd55a (3D local ticks): (1) switch off must reproduce solver_cd52a on the 16^3 sound wave; (2) switch on, same test (no stiff cells: no patch expected)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
for t in off on; do d=chk55_sound16_$t; rm -rf $d; mkdir $d; cp sound3d_n16_var/ic.l3d sound3d_n16_var/params.dat $d/; cp ../build/solver_cd55a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256); printf 'project: LagForce FixedVariational\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: check of solver_cd55a\nDO_NOT_CANCEL\n' > $d/OWNER.txt; done
bash local3d_run.sh chk55_sound16_off 29 1 $E GFS_VAR_BLOCK_KDK=0
bash local3d_run.sh chk55_sound16_on 29 1 $E GFS_VAR_BLOCK_KDK=6 GFS_VAR_BLOCK_REGION=3
echo done
