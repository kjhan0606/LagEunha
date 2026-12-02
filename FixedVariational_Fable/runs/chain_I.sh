#!/bin/bash
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
until [ -f sedov3d_cd15_k1_fit_chord_local/snap_000002.l3d ] && ! grep -q . <(for p in $(pgrep -u kjhan -x solver); do [ "$(readlink /proc/$p/cwd)" = "$PWD/sedov3d_cd15_k1_fit_chord_local" ] && echo $p; done); do sleep 20; done
./local3d_run.sh sedov3d_cd16_nb_fit_chord_pz_local 13-24 12 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_AV_FIT=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1
