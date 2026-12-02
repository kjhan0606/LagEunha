#!/bin/bash
#SBATCH -p a10,a40,a100,a100_pcie,h100,h200
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 24
#SBATCH -t 10:00:00
#SBATCH -o slurm-%x-%j.out
# LagForce dynamic variational, stage-discrete contracted contact (solver_cd11a: cd4a + pair-signal impedance + impedance heat split + strain switch (unified NABS law)) (Claude Fable session, 2026-11-25). See OWNER.txt.
set -euo pipefail
cd "$1"
sha256sum -c input.sha256
exec 9>worker.lock
flock -n 9
if [[ "${2:-new}" = resume ]]; then test -s variational.chk; else test ! -e variational.chk; fi
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_THREADING_LAYER=GNU OPENBLAS_NUM_THREADS=1 OMP_PLACES=cores OMP_PROC_BIND=close
export LAG3D_DYNAMIC_VARIATIONAL=1 LAG3D_CHECKPOINT=1 LAG3D_WRITE_WEIGHTS=1 LAG_VAR_GRAPH_PCG=1 LAG3D_VAR_EXTENSIVE_ENERGY=1 LAG3D_VAR_REUSE_ENDPOINT=1 LAG3D_EARLY_PLANES=1 LAG3D_MEASURED_ACOUSTIC_RETRY=1 LAG3D_PREDICT_ACOUSTIC_STAGE=1 LAG3D_CONTACT_PCG=1 LAG3D_CHUNK_SECONDS=34000
export LAG3D_VAR_AV_SYMMETRIC=1 LAG3D_VAR_FACE_BOUND_HESSIAN=1 LAG3D_VAR_AV_BOUND_IMPEDANCE=1 LAG3D_CONTACT_DISCRETE=1 LAG3D_CONTACT_TIMING=1 LAG3D_VAR_PARALLEL_PREPARE=1 LAG_VAR_GRAPH_AMG=1 GFS_VAR_AV_PAIR_SIGNAL=1 GFS_VAR_AV_IMPEDANCE_SPLIT=1 GFS_VAR_AV_STRAIN_SWITCH=2 LAG3D_SUPPORT_SAME_DT=1
# extra environment (third argument onwards), e.g. GFS_VAR_OWNERSHIP_SCALE=9 GFS_VAR_AV_COMPRESSIVE=1
for kv in "${@:3}"; do export "$kv"; done
env | grep -E "^(GFS_VAR|LAG3D_SUPPORT)" | sort
rc=0
srun --cpu-bind=cores ./solver params.dat >"log-$SLURM_JOB_ID" 2>&1 || rc=$?
echo "solver exit=$rc (75 = stopped at the time chunk with a checkpoint; no automatic resubmission)"
