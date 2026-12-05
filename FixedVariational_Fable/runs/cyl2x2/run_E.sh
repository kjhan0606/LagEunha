#!/bin/bash
# Arm E of the Astra-8 experiment: row-sum diffusion limits (GFS_VAR_DIFF_LIMIT_ROWSUM=1, build2d/v212), current contact rule.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.5 \
  --exe build2d/v212/native.exe --lib build2d/v212/libpressure_variational.so --nice 10 --out runs/cyl2x2/E_rowsum --cores 41-56 --dump-dt 0.1 \
  --set GFS_VAR_TRACK_IDS=64074,64075 --set GFS_VAR_DIFF_LIMIT_ROWSUM=1 > runs/cyl2x2/local_E_rowsum.out 2>&1
echo "[$(date '+%Y-%m-%d %H:%M')] cyl2x2 E_rowsum finished: $(tail -c 160 runs/cyl2x2/local_E_rowsum.out | tr '\n' ' ')" >> runs/JOBS.txt
