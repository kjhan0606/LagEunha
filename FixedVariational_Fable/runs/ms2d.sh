#!/bin/bash
# EXPERIMENT (no default change, user approved 2026-12-04): 2D family $1 with build2d/$VER (default v177b) and the mesh spring
# GFS_VAR_MESH_SPRING=$2, GFS_VAR_MESH_SPRING_MODE=$3 (0 thermal coefficient, 1 strain), output runs/$4_$1_t*; $CORES from the caller
s=$(date +%s)
FAM=kg_$1 NEW=$4_$1 VER=${VER:-v177b} EXTRA="--set GFS_VAR_MESH_SPRING=$2 --set GFS_VAR_MESH_SPRING_MODE=$3" bash /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/rerun_family.sh; rc=$?
echo "[$(date '+%Y-%m-%d %H:%M')] ms2d $1 spring=$2 mode=$3 ($4): rc=$rc wall=$(( $(date +%s)-s )) s, cores $CORES" >> /gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/JOBS.txt
