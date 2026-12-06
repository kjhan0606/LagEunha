#!/bin/bash
# nine 2D families with the ownership bound on (v233, k = 10): outputs runs/ob10_<family>_t*
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
echo "ob10 $(TAG=ob10 EXTRA="--set GFS_VAR_OWNERSHIP_BOUND=10" sbatch --parsable --export=ALL --job-name=LAGFORCE_own_fam_ob10 --output=runs/own_test/slurm-fam-ob10-%j.out --error=runs/own_test/slurm-fam-ob10-%j.err runs/own_test/fam233.sbatch)" | tee -a runs/own_test/submitted.txt
