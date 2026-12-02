#!/bin/bash
# whole-mesh continuation of the Taylor-Green Re=1600 run (control of the local-tick run), on the cylinder's cores when it has finished
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
until grep -q '"rc"' local-cyl2d_v118_final_ms2_t3.50025.out 2>/dev/null; do sleep 30; done
bash local3d_run.sh tgv64_re1600_ms2_whole 41-46 6 GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1 GFS_VAR_METRIC_SPLIT=2 LAG3D_VAR_VISCOSITY_NU=6.25e-4 GFS_VAR_BLOCK_KDK=0
