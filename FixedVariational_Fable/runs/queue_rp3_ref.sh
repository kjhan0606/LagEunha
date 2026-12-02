#!/bin/bash
# Eulerian references for the 256-per-unit 2D Riemann problem (configuration 3, t=0.3): 256^2 and 348^2 (same resolution), then 1600^2
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/riemann2d_ref
export OPENBLAS_NUM_THREADS=1
for n in 256 348; do [ -f config3_n$n.npz ] || taskset -c 29 /home/kjhan/miniconda3/bin/python3 euler2d_ref.py --config 3 --n $n --tend 0.3 --out config3_n$n.npz > config3_n$n.log 2>&1; done
[ -f config3_n1600.npz ] || taskset -c 29 /home/kjhan/miniconda3/bin/python3 euler2d_ref.py --config 3 --n 1600 --tend 0.3 --out config3_n1600.npz > config3_n1600.log 2>&1
echo done
