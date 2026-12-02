#!/bin/bash
# 2D family $1 rerun with build2d/v158 and GFS_VAR_KIN_GEOM=1 ($CORES from the sbatch wrapper)
FAM=final_$1 NEW=kg_$1 VER=v158 EXTRA="--set GFS_VAR_KIN_GEOM=1" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh
