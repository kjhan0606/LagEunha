#!/bin/bash
# Cylinder with the metric split: continue after the first segment with the checkpoint times of the Riemann reference
# (0.5005 0.751 1.0011 1.2515 ...), build v118 (= v117 results, slip graph derived), cores 41-46; score t=0.25025 first.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-cyl2d_v117_final_ms2_t0.25025.out 2>/dev/null; do sleep 30; done
grep -q '"rc": 0' runs/local-cyl2d_v117_final_ms2_t0.25025.out || exit 1
OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 analysis/cyl_compare.py 0.25025 u=runs/cyl2d_v110_final_u_t0.25025 ms2=runs/cyl2d_v117_final_ms2_t0.25025 > runs/cyl_ms2_t0.25025.score 2>&1
ic=$(python3 -c "import json;print(json.loads(open('runs/local-cyl2d_v117_final_ms2_t0.25025.out').read().strip().splitlines()[-1])['output'])")
U="--set GFS_VAR_PAIR_BLOCK=1 --set GFS_VAR_BLOCK_KDK=6 --set GFS_VAR_WALL_APPROACH=0 --set GFS_VAR_BOUND_COUPLED=1 --set GFS_VAR_METRIC_SPLIT=2"
IC=$ic TARGETS="0.5005 0.751 1.0011 1.2515 1.50165 1.752 2.002 2.252 2.502 2.752 3.002 3.25205 3.50025" CORES=41-46 VER=v118 TAG=_ms2 EXTRA="$U" bash runs/chain_CYL.sh
