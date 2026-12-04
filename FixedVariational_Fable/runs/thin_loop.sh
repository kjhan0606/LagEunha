#!/bin/bash
# every 2 h: thin the finished segments of the subsonic cylinder production run (snapshots every 0.5 kept); stops when the run script is gone
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
while [ -d /proc/$1 ]; do sleep 7200; THIN_ONLY=runs/subcyl800_m03_v178 OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 runs/thin_snapshots.py DELETE > runs/thin_loop.out 2>&1; done
THIN_ONLY=runs/subcyl800_m03_v178 OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 runs/thin_snapshots.py DELETE > runs/thin_loop.out 2>&1
