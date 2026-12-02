#!/bin/bash
# After the RT regression (cores 19-24): 3D Sedov 64^3 to t=0.008 with solver_cd52a, split + implicit repulsion
# (reference runs/sedov3d_cd48_close), then with the split alone.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-bk_rt_ms2_t4.0.out 2>/dev/null || grep -l '"rc": -\?[1-9]' runs/local-bk_rt_ms2_t*.out > /dev/null 2>&1; do sleep 60; done
E="GFS_VAR_AV_FIT=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_NATIVE_FLOOR=0 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_STRAIN_SWITCH=0 GFS_VAR_BLOCK_KDK=0 GFS_VAR_BOUND_COUPLED=1 GFS_VAR_OWNERSHIP_SCALE=1e9 GFS_VAR_PAIR_BLOCK=1 GFS_VAR_VOLUME_MATCH=2 GFS_VAR_WALL_APPROACH=0 GFS_VAR_WEIGHT_LOCAL=8 GFS_VAR_WEIGHT_PAIR_IMPEDANCE=1 LAG3D_SUPPORT_SAME_DT=1"
for tag in sq2ms ms2; do
  d=runs/sedov3d_cd52_full_$tag; mkdir $d || continue
  cp runs/sedov3d_cd48_close/ic.l3d runs/sedov3d_cd48_close/params.dat $d/; cp build/solver_cd52a $d/solver; (cd $d && sha256sum solver params.dat ic.l3d > input.sha256)
  printf 'project: LagForce FixedVariational (Claude session 2026-11-30)\nrepo: /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1\npurpose: 3D Sedov 64^3 to t=0.008, solver_cd52a, %s\nDO_NOT_CANCEL\n' $tag > $d/OWNER.txt
  X="GFS_VAR_METRIC_SPLIT=2"; [ $tag = sq2ms ] && X="$X GFS_VAR_AV_SQUEEZE=2"
  bash runs/local3d_run.sh sedov3d_cd52_full_$tag 19-24 6 $E $X
done
echo done
