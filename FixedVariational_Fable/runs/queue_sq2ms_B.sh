#!/bin/bash
# Regressions of v119 with GFS_VAR_METRIC_SPLIT=2 + GFS_VAR_AV_SQUEEZE=2 on cores 25-28,39: 2D Noh, 2D Sedov, Gresho to 1.2.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
M=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research
X="--set GFS_VAR_METRIC_SPLIT=2 --set GFS_VAR_AV_SQUEEZE=2"
U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1"
bash runs/noh2d_run.sh v119 sq2ms 25-28,39 $X > runs/noh2d_v119_sq2ms.score 2>&1
VER=v119 bash runs/bk_test.sh sedov_sq2ms sedov $M/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat 0.1 25-28,39 $U $X
IC0=$M/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/khout.000001.dat TARGETS=".6 1.2" CORES=25-28,39 VER=v119 TAG=_sq2ms EXTRA="$U $X" bash runs/chain_GLONG2.sh
echo done
