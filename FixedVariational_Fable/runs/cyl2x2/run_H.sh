#!/bin/bash
# Arm H (2026-12-06): arm D (elastic contact, no diffusion limits) with the pair patches and 256 ticks of arm G, on the
# bit-identical speed build v218: the elastic-contact half of the 2x2 at the speed of G.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.5 \
  --exe build2d/v218/native.exe --lib build2d/v218/libpressure_variational.so --nice 10 --out runs/cyl2x2/H_elastic_pair_v218 --cores 41-56 --dump-dt 0.1 \
  --set GFS_VAR_TRACK_IDS=64074,64075 --set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300 --set GFS_VAR_CONTACT_ELASTIC=1 \
  --set GFS_VAR_BLOCK_PAIR=1 --set GFS_VAR_BLOCK_KDK=8 > runs/cyl2x2/local_H_elastic_pair_v218.out 2>&1
echo "[$(date '+%Y-%m-%d %H:%M')] cyl2x2 H_elastic_pair_v218 finished: $(tail -c 160 runs/cyl2x2/local_H_elastic_pair_v218.out | tr '\n' ' ')" >> runs/JOBS.txt
