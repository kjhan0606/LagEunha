#!/bin/bash
# every 2 h: thin the finished segments of the viscous cylinder runs (snapshots every 0.5 kept) while any subcyl_run.sh of this tree is alive
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
alive(){ for p in "$@"; do [ -d /proc/$p ] && return 0; done; return 1; }
while alive "$@"; do sleep 7200; THIN_ONLY=runs/subcyl800_m03_re OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 runs/thin_snapshots.py DELETE > runs/thin_loop2.out 2>&1; done
