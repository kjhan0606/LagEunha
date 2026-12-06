#!/bin/bash
# one-at-a-time ablations of the 2D default (build v218), nine families each: tag, switch
cd /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
sub(){ TAG=$1 EXTRA="--set $2" sbatch --parsable --export=ALL --job-name=LAGFORCE_abl_$1 --output=runs/ablate/slurm-$1-%j.out --error=runs/ablate/slurm-$1-%j.err runs/reg218/fam.sbatch | sed "s/^/$1 $2 -> /"; }
sub xcd GFS_VAR_CONTACT_DISCRETE=0
sub xk0 GFS_VAR_BLOCK_KDK=0
sub xsq GFS_VAR_AV_SQUEEZE=0
sub xw4 GFS_VAR_WEIGHT_LOCAL=4
sub xpb GFS_VAR_PAIR_BLOCK=0
sub xhe GFS_VAR_HEAT_EXACT=0
