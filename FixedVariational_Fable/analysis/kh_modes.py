#!/usr/bin/env python3
"""Seeded KH mode amplitude M(t) (McNally 2012 Eq. 6-9) for several runs, using the
repository's own Exam/Tests3D/KH3D/analyze.py definitions. Read-only on the snapshots."""
import sys,glob,json,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/KH3D');sys.path.insert(0,C+'/Exam/Tests3D/common')
import analyze,lag3d_io
R=C+'/Research/'
runs={'riemann':R+'VariationalSharedFaceEvolution_20261120_v1/native3d/kh_mcnally_matched/riemann/snap_*.l3d',
      'dynamic_var':R+'VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native/pressure_work_3d/runs/kh3d-common-from-ic/snap_*.l3d',
      'fixed_var':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh3d_fixw/snap_*.l3d',
      'fixed_v9sym':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh3d_fixw_v9sym/snap_*.l3d',
      'dyn_cd':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/kh3d_dyncd/snap_*.l3d'}
sig=2.8295192159561875;out={}
for k,p in runs.items():
    rows=[]
    for f in sorted(glob.glob(p)):
        d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d)
        rows.append((float(m['time']),float(analyze.mode_amplitude(d)),float(rho.min()),float(rho.max())))
    rows.sort();out[k]=rows
ts=sorted({round(t,3) for r in out.values() for t,_,_,_ in r})
print('linear theory sigma = %.4f ; M(t) and [rho_min,rho_max]'%sig)
print('%6s '%'t'+' '.join('%28s'%k for k in out))
for t in ts:
    line='%6.3f '%t
    for k in out:
        m=[r for r in out[k] if abs(r[0]-t)<2e-3]
        line+=' '+('%10.5f [%5.3f,%6.3f]    '%(m[0][1],m[0][2],m[0][3]) if m else ' '*28)
    print(line)
for k,rows in out.items():
    t=np.array([r[0] for r in rows]);M=np.array([r[1] for r in rows])
    if len(t)>1:
        s=(M>=1.5*M[0])&(M<=0.06)
        if s.sum()>=3:
            a=np.polyfit(t[s],np.log(M[s]),1)[0];print('%-12s sigma_fit=%.4f  ratio to linear=%.4f  (%d points, t=%.2f..%.2f)'%(k,a,a/sig,s.sum(),t[s].min(),t[s].max()))
        else:print('%-12s not enough points in the linear window yet (%d)'%(k,s.sum()))
json.dump(out,open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/kh_modes.json','w'))
