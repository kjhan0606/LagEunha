#!/bin/bash
# KH 256x512 Re=1e5: continue from the whole-mesh split state at t=1.5 with LOCAL TICKS (build2d/v122, patch K=8), cores 1-6.
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
until grep -q '"rc"' runs/local-kh2d_v118_n256_re1e5_ms2_t1.5.out 2>/dev/null; do sleep 30; done
grep -q '"rc": 0' runs/local-kh2d_v118_n256_re1e5_ms2_t1.5.out || exit 1
ic=$(python3 -c "import json;print(json.loads(open('runs/local-kh2d_v118_n256_re1e5_ms2_t1.5.out').read().strip().splitlines()[-1])['output'])")
VER=v122 TAG=_ms2r8 EXTRA="--set GFS_VAR_METRIC_SPLIT=2 --set GFS_VAR_BLOCK_REGION=8" IC0=$ic TARGETS="1.6 2.0 2.5 3.0 3.5 4.0" CORES=1-6 bash runs/chain_KH256b.sh
echo done
