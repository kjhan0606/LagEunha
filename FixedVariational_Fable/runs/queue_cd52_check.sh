#!/bin/bash
# solver_cd52a on one core (29): 12 steps without switches (identity with runs/sedov3d_cd48_close), then 12 steps with
# GFS_VAR_METRIC_SPLIT=2 + GFS_VAR_AV_SQUEEZE=2 (work defect / energy).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BLOCK_KDK=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
timeout 330 bash runs/local3d_run.sh sedov3d_cd52_ident 29 1 $E
timeout 400 bash runs/local3d_run.sh sedov3d_cd52_sq2ms 29 1 $E GFS_VAR_METRIC_SPLIT=2 GFS_VAR_AV_SQUEEZE=2
echo done
