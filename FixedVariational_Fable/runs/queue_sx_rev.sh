#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
VER=v136 NAME=sx_freeearly ENVJ=src2d/env/sedov2d.json IC0=/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.000001.dat TARGETS="0.025" CORES=59,60,61 EXTRA="--set GFS_VAR_BLOCK_REJECT=1 --set GFS_MATERIAL_DT=0.025" bash runs/chain_ADOPTED2D.sh
o=$(python3 -c "import json;print(json.loads(open('runs/local-sx_freeearly_t0.025.out').read().strip().splitlines()[-1])['output'])")
VER=v136 NAME=sx_caplate ENVJ=src2d/env/sedov2d.json IC0=$o TARGETS="0.1" CORES=59,60,61 EXTRA="--set GFS_VAR_BLOCK_REJECT=1" bash runs/chain_ADOPTED2D.sh
