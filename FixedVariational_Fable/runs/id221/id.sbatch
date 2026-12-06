#!/bin/bash -l
#SBATCH --job-name=LAGFORCE_id221
#SBATCH --partition=a10,a40
#SBATCH --account=kias
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --chdir=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
#SBATCH --time=04:00:00
#SBATCH --output=runs/id221/slurm-%j.out
#SBATCH --error=runs/id221/slurm-%j.err
# LagForce FixedVariational: v221 against v218 on the first segment of nine families and on the Re 20 cylinder. DO_NOT_CANCEL
set -uo pipefail
module purge
module load intel/tbb intel/compiler-rt intel/umf intel/compiler/2025.3.0 intel/mpi/2021.17 cuda/13.0.2
export LD_LIBRARY_PATH=/opt/ohpc/pub/compiler/gcc/13.2.0/lib64:/opt/ohpc/pub/cuda/13.0.2/lib64:${LD_LIBRARY_PATH:-}
export PATH=/home/kjhan/miniconda3/bin:$PATH
CORES=$(awk '/Cpus_allowed_list/{print $2}' /proc/self/status)
R=runs/id221; : > $R/results.txt
one(){ local f=$1 T=$2; local seg=$(python3 -c "
import glob,json
d=[(json.load(open(p+'/launch.json'))['tstop'],p) for p in glob.glob('runs/al_${f}_t*') if p.split('_t')[-1][0] in '0123456789.']
d.sort(); print(d[0][1])"); local ic=$(python3 -c "import json;print(json.load(open('$seg/launch.json'))['ic'])")
 for B in v218 v221; do python3 src2d/run2d.py --env $seg/environment.json --ic $ic --params $seg/params.dat --tstop $T --exe build2d/$B/native.exe --lib build2d/$B/libpressure_variational.so --out $R/${f}_$B --cores $CORES --dump-dt 1000 --set OMP_NUM_THREADS=16 > $R/local_${f}_$B.out 2>&1
  echo "$f $B rc $(grep -c '"rc": 0' $R/local_${f}_$B.out)" >> $R/results.txt; done; }
one cyl 0.02; one kepler 0.05; one khi 0.05; one noh 0.05; one rp3 0.004; one gresho 0.05; one rp12 0.005; one rt 0.02; one sedov2d 0.01
cy(){ python3 src2d/run2d.py --env runs/subcyl_env_re20c.json --ic runs/subcyl800_m03_re20_v197/to_t10/cylmat.006911.dat --params runs/subcyl800_m03_re20_v197/ic/params.dat --tstop 10.002 --exe build2d/$2/native.exe --lib build2d/$2/libpressure_variational.so --out $R/re20_$1 --cores $CORES --dump-dt 1000 --set OMP_NUM_THREADS=16 $3 > $R/local_re20_$1.out 2>&1; echo "re20_$1 rc $(grep -c '"rc": 0' $R/local_re20_$1.out)" >> $R/results.txt; }
cy v218_nocap v218 "--set GFS_VAR_CONDUCTION_IMPLICIT=0 --set GFS_VAR_STRESS_LIMIT_X=1e300"; cy v221_default v221 ""; cy v218_default v218 ""; cy v221_limits v221 "--set GFS_VAR_CONDUCTION_IMPLICIT=1"
echo done >> $R/results.txt
echo "[$(date '+%Y-%m-%d %H:%M')] id221 (Slurm $SLURM_JOB_ID) finished: $(tr '\n' ';' < $R/results.txt)" >> runs/JOBS.txt
