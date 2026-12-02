#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-gresho2d_v38_nb_fit_z1_vm_t03.out 2>/dev/null; do sleep 20; done
runs/local3d_run.sh sedov3d_cd15_k9_fit_chord 48-59 12 GFS_VAR_OWNERSHIP_SCALE=9 GFS_VAR_AV_FIT=1 GFS_VAR_VOLUME_MATCH=2
runs/local3d_run.sh sedov3d_cd15_k9_fit_u2 48-59 12 GFS_VAR_OWNERSHIP_SCALE=9 GFS_VAR_AV_FIT=1 GFS_VAR_WEIGHT_IMPEDANCE_FACTOR=2
