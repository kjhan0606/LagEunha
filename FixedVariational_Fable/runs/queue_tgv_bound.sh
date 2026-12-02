#!/bin/bash
# Taylor-Green Re=1600 from the t=1.5 checkpoint to t=1.52 with the row bound times 1, 2, 4 (cores 19-24).
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs
for f in 2 4 1; do bash local3d_run.sh tgv_bound_f$f 19-24 6 "$@" LAG3D_VAR_COUPLED_BOUND_FACTOR=$f; done
echo done
