#!/bin/bash
# Equivalence check of the HEAT_EXACT default (v161 / solver_cd68a, no switches) against runs/kg_noh_t0.6 and runs/defchk_sedov3d_cd66a
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
python3 src2d/run2d.py --env runs/defchk_env_noh_nokg.json --ic runs/noh2d_ic/rp09/khout.000001.dat --params runs/kg_noh_t0.6/params.dat --tstop 0.6 --exe build2d/v161/native.exe --lib build2d/v161/libpressure_variational.so --nice 10 --out runs/defchk_noh2d_v161 --cores 41 > runs/local-defchk_noh2d_v161.out 2>&1 &
cd runs/defchk_sedov3d_cd68a
export OMP_NUM_THREADS=6 MKL_NUM_THREADS=6 MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1
taskset -c 11-12,60-63 ./solver params.dat > log-local 2>&1
wait
echo "[$(date '+%Y-%m-%d %H:%M')] defchk_he finished (runs/defchk_noh2d_v161, runs/defchk_sedov3d_cd68a)" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
