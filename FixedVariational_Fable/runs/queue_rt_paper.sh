#!/bin/bash
# RT final candidate (generator gravity) 1.25 -> 4.0 (manuscript time) once the long Gresho volume-matching run has released cores 31,38-42
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -aq '"rc"' runs/local-gresho2d_v66_final_proj_long_t3.0.out 2>/dev/null; do sleep 30; done
sleep 5
TEST=rt IC0=runs/rt2d_v62_gen_seg5/rtout.002002.dat TARGETS="1.5 1.75 2.0 2.25 2.5 2.75 3.0 3.25 3.5 3.75 4.0" CORES=31,38-42 VER=v66 runs/chain_PAPER.sh > runs/chain_PAPER_rt.out 2>&1
