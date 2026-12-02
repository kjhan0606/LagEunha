#!/bin/bash
# 2D regression of the local ticks (build2d/v129, GFS_VAR_BLOCK_REGION=3, guard 2): Riemann problem (split) and Sedov (default flags)
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
(BUILD=v129 NAME=rp3r_n128_ms2lt ICDIR=runs/ic_new/rp3r_n128_unit TARGETS="0.0333333333333 0.0666666666667 0.1" CORES=13-17 DT=.00008 DUMP=.0333333333333 EXTRA="--set GFS_VAR_METRIC_SPLIT=2 --set GFS_VAR_BLOCK_REGION=3" bash runs/chain_NEW2.sh; echo rp3 done) &
(VER=v129 bash runs/bk_test.sh sedov_lt sedov /gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat 0.1 18-23 --set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_BLOCK_REGION=3; echo sedov done) &
wait; echo done
