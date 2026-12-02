#!/bin/bash
# 3D sound-wave convergence: variational (solver_cd52a, default flags) on cores 13-18, Riemann operator on cores 38,59-63.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BLOCK_KDK=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
(for n in 16 32 64; do bash runs/local3d_run.sh sound3d_n${n}_var 13-18 6 $E; done) &
(for n in 16 32 64; do bash runs/sound3d_n${n}_riemann/run.sh 38,59-63 6; done) &
wait; echo done
