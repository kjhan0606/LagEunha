#!/bin/bash
# After the metric-split Gresho regression: Yee vortex 64^2 and 128^2 with v114 + GFS_VAR_METRIC_SPLIT=2 on the same cores,
# then the 3D Sedov identity check of solver_cd49a without the switch (first 20 steps against runs/sedov3d_cd48_close).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-gresho2d_v114_final_ms2_long_t1.2.out 2>/dev/null || grep -q '"rc": -\?[1-9]' runs/local-gresho2d_v114_final_ms2_long_t.6.out 2>/dev/null; do sleep 30; done
BUILD=v114 NAME=yee64_ms2 ICDIR=runs/ic_new/yee64 TARGETS="0.5 1.0" CORES=13-18 DT=.00025 EXTRA="--set GFS_VAR_METRIC_SPLIT=2" bash runs/chain_NEW2.sh
BUILD=v114 NAME=yee128_ms2 ICDIR=runs/ic_new/yee128 TARGETS="0.5 1.0" CORES=13-18 DT=.000125 EXTRA="--set GFS_VAR_METRIC_SPLIT=2" bash runs/chain_NEW2.sh
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BLOCK_KDK=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
timeout 100 bash runs/local3d_run.sh sedov3d_cd49_ident 13-18 6 $E
echo done
