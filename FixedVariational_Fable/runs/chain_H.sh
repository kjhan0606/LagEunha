#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-sedov2d_v40_split_chord.out 2>/dev/null && grep -q '"rc"' runs/local-sedov2d_v40_split_chord_z1.out 2>/dev/null; do sleep 20; done
runs/local3d_run.sh sedov3d_cd15_k9_local 38-47 10 GFS_VAR_OWNERSHIP_SCALE=9
