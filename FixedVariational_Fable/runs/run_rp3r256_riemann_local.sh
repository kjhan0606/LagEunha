#!/bin/bash
# Riemann operator, 2D Riemann problem at 256 per unit, on the login-node GPU (wrapper records the exit status and signals).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
trap 'echo "wrapper got a signal at $(date)" >> runs/rp3r256_riemann_local.status' HUP INT TERM
echo "started $(date)" > runs/rp3r256_riemann_local.status
/home/kjhan/miniconda3/bin/python3 runs/riemann_run2d.py --ic runs/ic_new/rp3r_n256_unit/khout.000001.dat --params runs/ic_new/rp3r_n256_unit/params.dat \
  --name rp3r_n256_riemann_local --cores 41-46,59-61,63 --dt .00001 --dump-dt .0333333333333 --set CUDA_VISIBLE_DEVICES=0 0.1 > runs/local-rp3r_n256_riemann_local.out 2>&1
echo "runner exit $? at $(date)" >> runs/rp3r256_riemann_local.status
