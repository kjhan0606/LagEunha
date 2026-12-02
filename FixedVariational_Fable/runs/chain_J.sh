#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-sedov2d_v42_k1_fit_chord_pz.out 2>/dev/null && grep -q '"rc"' runs/local-sedov2d_v42_nb_fit_chord_pz.out 2>/dev/null; do sleep 20; done
runs/local3d_run.sh sedov3d_cd16_k1_fit_chord_pz_local 38-47 10 GFS_VAR_AV_FIT=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1
