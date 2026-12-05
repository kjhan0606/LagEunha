#!/bin/bash
# Arm G (2026-12-06) = arm F on build v215 (same settings; v215 = bit-identical speed build): exact diffusion as in C (no limits, build2d/v215) with cheaper / deeper local ticks:
# GFS_VAR_BLOCK_PAIR=1 (only the cells whose own bound is below the macro step are ticked) and GFS_VAR_BLOCK_KDK=8
# (up to 256 ticks per macro step). Speed test of the existing switches; same contact rule as A and C.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.5 \
  --exe build2d/v215/native.exe --lib build2d/v215/libpressure_variational.so --nice 10 --out runs/cyl2x2/G_pair_kdk8_v215 --cores 57-72 --dump-dt 0.1 \
  --set GFS_VAR_TRACK_IDS=64074,64075 --set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300 \
  --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_BLOCK_KDK=8 > runs/cyl2x2/local_G_pair_kdk8_v215.out 2>&1
echo "[$(date '+%Y-%m-%d %H:%M')] cyl2x2 G_pair_kdk8_v215 finished: $(tail -c 160 runs/cyl2x2/local_G_pair_kdk8_v215.out | tr '\n' ' ')" >> runs/JOBS.txt
