#!/bin/bash
# 2D runs with the new compiled default (build2d/v159): $1 = which; $CORES from the sbatch wrapper
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
N="--set GFS_VAR_PRESCRIBED_ORBIT_ID=2608 --set GFS_VAR_PRESCRIBED_RADIAL=1 --set GFS_VAR_CENTRAL_CX=1 --set GFS_VAR_CENTRAL_CY=1 --set GFS_VAR_PRESCRIBED_RMIN=100 --set GFS_VAR_PRESCRIBED_RMAX=0"
case $1 in
 gresho_late) VER=v159 NAME=kg_gresho ENVJ=src2d/env/gresho.json IC0=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kg_gresho_t1.8/khout.004128.dat PARAMS=runs/gresho2d_v13_NABS2/params.dat TARGETS="2.4 3.0" DUMP=0.3 EXTRA="--set GFS_MATERIAL_DT=0.3" bash runs/chain_ADOPTED2D.sh;;
 abl_gresho) VER=v159 NAME=abl_novm_gresho ENVJ=src2d/env/gresho.json IC0=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/gresho_refine128_t03/khout.000001.dat PARAMS=runs/gresho2d_v13_NABS2/params.dat TARGETS=".6 1.2" DUMP=0.3 EXTRA="--set GFS_MATERIAL_DT=0.3 --set GFS_VAR_VOLUME_MATCH=0" bash runs/chain_ADOPTED2D.sh;;
 abl_noh) VER=v159 NAME=abl_novm_noh ENVJ=src2d/env/gresho.json IC0=runs/noh2d_ic/rp09/khout.000001.dat PARAMS=runs/noh2d_ic/rp09/params.dat TARGETS=0.6 DUMP=0.2 EXTRA="--set GFS_MATERIAL_DT=0.2 $N --set GFS_VAR_VOLUME_MATCH=0" bash runs/chain_ADOPTED2D.sh;;
 rp3r256) VER=v159 NAME=kg_rp3r256 ENVJ=src2d/env/gresho.json IC0=runs/ic_new/rp3r_n256_unit/khout.000001.dat PARAMS=runs/ic_new/rp3r_n256_unit/params.dat TARGETS="0.0333333333333 0.0666666666667 0.1" DUMP=.0333333333333 EXTRA="--set GFS_MATERIAL_DT=.0333333333333" bash runs/chain_ADOPTED2D.sh;;
esac
echo "$1 rc=$?"
