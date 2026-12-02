#!/usr/bin/env python3
"""Nearest-generator distance d/h per snapshot (periodic box) for several KH runs. Read-only."""
import sys,glob,numpy as np
from scipy.spatial import cKDTree
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io
R=C+'/Research/'
runs={'riemann':R+'VariationalSharedFaceEvolution_20261120_v1/native3d/kh_mcnally_matched/riemann/snap_*.l3d',
      'dynamic_var':R+'VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native/pressure_work_3d/runs/kh3d-common-from-ic/snap_*.l3d',
      'fixed_v6':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh3d_fixw/snap_*.l3d',
      'fixed_v9sym':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh3d_fixw_v9sym/snap_*.l3d'}
L=np.array([1,1,.25])
for k,p in runs.items():
    fs=sorted(glob.glob(p))[::2]
    print('==',k)
    for f in fs:
        d,m=lag3d_io.read_l3d(f);x=np.stack([d['x'],d['y'],d['z']],1)%L
        h=(L.prod()/len(x))**(1/3)
        dist,_=cKDTree(x,boxsize=L).query(x,k=2);q=dist[:,1]/h
        print('t=%.3f min=%.4f q001=%.3f q01=%.3f n<0.05=%d n<0.1=%d n<0.2=%d'%(float(m['time']),q.min(),np.quantile(q,.001),np.quantile(q,.01),(q<.05).sum()//1,(q<.1).sum(),(q<.2).sum()))
