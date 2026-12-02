#!/bin/bash
# 2D Riemann problem, smooth seam, variational: one segment to T1, then dense dumps (every DD) to T2.
#   bash runs/chain_rp3r_two_stage.sh <cores> <name> <T1> <T2> <DD>
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
NAME=$2 ICDIR=runs/ic_new/rp3r_n128_unit TARGETS="$3" CORES=$1 DT=.00008 DUMP=.04 bash runs/chain_NEW.sh || exit 1
ic=$(python3 -c "import json;print(json.loads(open('runs/local-$2_var_t$3.out').read().strip().splitlines()[-1])['output'])")
NAME=$2 ICDIR=runs/ic_new/rp3r_n128_unit IC0=$ic TARGETS="$4" CORES=$1 DT=.00008 DUMP=$5 bash runs/chain_NEW.sh
