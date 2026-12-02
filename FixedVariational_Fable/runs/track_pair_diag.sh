#!/bin/bash
# when the three diagnostic KH restarts reach t=2.75: distance of the pair 102560/102283 and the closest pair, appended to JOBS.txt
R=/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1
cd $R/runs
until grep -q '"rc"' local-diagkh_a.out local-diagkh_b.out local-diagkh_c.out 2>/dev/null && [ $(grep -l '"rc"' local-diagkh_?.out | wc -l) = 3 ]; do sleep 120; done
OPENBLAS_NUM_THREADS=1 taskset -c 29 /home/kjhan/miniconda3/bin/python3 - > track_pair_diag.out 2>&1 <<'PY'
import sys,glob,numpy as np
sys.path.insert(0,'../analysis'); import kepler_score as ks
from scipy.spatial import cKDTree
for x,lab in (('a','old metric (KIN_GEOM=0)'),('b','KIN_GEOM=1 + SQUEEZE=3'),('c','default')):
    for p in sorted(glob.glob('diagkh_%s/khout.*.dat'%x),key=ks.stamp)[1:]:
        a=ks.state(p); ii=np.where(a[:,12]==102560)[0][0]; jj=np.where(a[:,12]==102283)[0][0]
        dx=a[ii,:2]-a[jj,:2]; dx[0]-=round(dx[0]); dx[1]-=2*round(dx[1]/2); h=np.sqrt(.5*(a[ii,8]+a[jj,8]))
        xx=np.c_[a[:,0]%1,a[:,1]%2]; q,j=cKDTree(xx,boxsize=[1.0,2.0]).query(xx,k=2); dm=q[:,1]/np.sqrt(a[:,8])
        print('%s %-26s t %.4f pair d/h %.4f | closest pair d/h %.4f, pairs<0.05h %d'%(x,lab,ks.stamp(p),np.hypot(*dx)/h,dm.min(),(dm<.05).sum()//2))
PY
cat track_pair_diag.out | sed "s/^/  /" | (echo "[$(date '+%Y-%m-%d %H:%M')] KH pair diagnostic (t=2.5 -> 2.75):"; cat) >> JOBS.txt
