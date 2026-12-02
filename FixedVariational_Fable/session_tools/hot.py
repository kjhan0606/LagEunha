import sys,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1';sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io
P=C+'/Research/'
runs={'riemann':P+'Sedov3DRiemann_20261120_v1/output_validation/mean_trace/paper-cost-glass-475530/snap_000002.l3d',
'dynamic':P+'VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native/pressure_work_3d/runs/glass-sedov-common-to002.W5KA8M/snap_000002.l3d',
'fixed_v6':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v6/snap_000002.l3d','fixed_sym':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v9sym/snap_000002.l3d'}
d0,m0=lag3d_io.read_l3d('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v6/snap_000000.l3d');o=np.argsort(d0['id']);d0={k:v[o] for k,v in d0.items()}
g=m0['gamma'];r0=d0['mass']/d0['vol'];P0=(g-1)*r0*d0['u'];hot=P0>1e-3
x0=np.c_[d0['x'],d0['y'],d0['z']];c=np.average(x0,axis=0,weights=d0['mass']*d0['u']);R0=np.linalg.norm(x0-c,axis=1)
# Sedov mass coordinate expectation: fraction of mass inside
for k,p in runs.items():
    d,m=lag3d_io.read_l3d(p);o=np.argsort(d['id']);d={q:v[o] for q,v in d.items()};rho=d['mass']/d['vol'] if np.all(d['vol']>0) else lag3d_io.density(d)
    x=np.c_[d['x'],d['y'],d['z']];R=np.linalg.norm(x-c,axis=1);P=(g-1)*rho*d['u']
    q=np.percentile(R[hot],[10,50,90]);qc=np.percentile(R[(~hot)&(R0<0.06)],[10,50,90])
    print('%-8s hot cells r p10/50/90 = %.4f %.4f %.4f | cold cells with r0<0.06: %.4f %.4f %.4f | hot P median %.0f'%(k,*q,*qc,np.median(P[hot])))
print('pre-shock heating: cells with r0 in [0.10,0.115] (outside shock at t=0.002), median K/K0-1:')
for k,p in runs.items():
    d,m=lag3d_io.read_l3d(p);o=np.argsort(d['id']);d={q:v[o] for q,v in d.items()};rho=d['mass']/d['vol'] if np.all(d['vol']>0) else lag3d_io.density(d)
    K=(g-1)*rho*d['u']/rho**g;K0=P0/r0**g;s=(R0>0.10)&(R0<0.115)
    print('  %-9s median %.3e  90%% %.3e'%(k,np.median(K[s]/K0[s]-1),np.percentile(K[s]/K0[s]-1,90)))
