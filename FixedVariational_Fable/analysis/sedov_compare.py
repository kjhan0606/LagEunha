#!/usr/bin/env python3
"""Same-IC 3D glass Sedov at one time: Riemann reference, dynamic variational, fixed-weight variational.
Read-only. Shell = 0.7..1.2 of the reference radius used in the existing audit (0.0958823570)."""
import sys,os,json,numpy as np
from scipy.spatial import cKDTree
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io
R=C+'/Research/'
snap=sys.argv[1] if len(sys.argv)>1 else 'snap_000002.l3d'
runs={'riemann':R+'Sedov3DRiemann_20261120_v1/output_validation/mean_trace/paper-cost-glass-475530/'+snap,
      'dynamic_var':R+'VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native/pressure_work_3d/runs/glass-sedov-common-to002.W5KA8M/'+snap,
      'dyn_cd':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_dyncd/'+snap,
      'fixed_var':'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v9sym/'+snap}
for a_ in sys.argv[2:]:
    k_,d_=a_.split('=',1);runs[k_]=d_+'/'+snap
Rs=0.09588235700884869;edges=np.linspace(.7,1.2,9)*Rs;res={}
for k,p in runs.items():
    if not os.path.exists(p):print(k,'missing',p);continue
    d,m=lag3d_io.read_l3d(p);g=m['gamma'];rho=lag3d_io.density(d);n=len(rho)
    o=np.argsort(d['id']);d={q:v[o] for q,v in d.items()};rho=rho[o]
    P=(g-1)*rho*d['u'];K=P/rho**g
    x=np.c_[d['x'],d['y'],d['z']];c=np.average(x,axis=0,weights=d['mass']*d['u'])
    r=x-c;rr=np.linalg.norm(r,axis=1);v=np.c_[d['vx'],d['vy'],d['vz']]
    vr=np.einsum('ij,ij->i',v,r)/np.maximum(rr,1e-30);vt=np.sqrt(np.maximum((v**2).sum(1)-vr**2,0))
    sh=(rr>=edges[0])&(rr<edges[-1]);V=d['mass']/rho
    E=float(np.sum(d['mass']*d['u']+.5*d['mass']*(v**2).sum(1)))
    L=np.array([m['box'][1]-m['box'][0],m['box'][3]-m['box'][2],m['box'][5]-m['box'][4]])
    tr=cKDTree(np.mod(x-np.array(m['box'][0::2]),L),boxsize=L);dd,_=tr.query(np.mod(x-np.array(m['box'][0::2]),L),k=2);h=(L.prod()/n)**(1/3)
    prof=[];scat=[]
    for a,b in zip(edges[:-1],edges[1:]):
        s=(rr>=a)&(rr<b);w=V[s]
        prof.append(float(np.sum(d['mass'][s])/np.sum(w)))
        scat.append((float(np.sqrt(np.average((np.log(rho[s])-np.average(np.log(rho[s]),weights=w))**2,weights=w))),
                     float(np.sqrt(np.average((np.log(K[s])-np.average(np.log(K[s]),weights=w))**2,weights=w)))))
    res[k]=dict(time=float(m['time']),n=n,E=E,rho_max=float(rho.max()),n_rho_gt4=int((rho>4).sum()),n_rho_gt3p5=int((rho>3.5).sum()),
        P_max=float(P.max()),vr_rms=float(np.sqrt(np.average(vr[sh]**2,weights=V[sh]))),vt_rms=float(np.sqrt(np.average(vt[sh]**2,weights=V[sh]))),
        Ekin_t_over_Eth_shell=float(np.sum(.5*d['mass'][sh]*vt[sh]**2)/np.sum(d['mass'][sh]*d['u'][sh])),
        min_sep_over_h=float(dd[:,1].min()/h),n_pairs_lt_0p1h=int((dd[:,1]<.1*h).sum()//2),shell_density=prof,shell_scatter_lnrho_lnK=scat,
        id_of_rho_max=int(d['id'][np.argmax(rho)]),K_at_rho_max=float(K[np.argmax(rho)]),P_at_rho_max=float(P[np.argmax(rho)]))
    res[k]['_arrays']=(rho,P,K,d['id'])
keys=[k for k in res]
def row(name,f):print('%-34s'%name+' '.join('%14s'%f(res[k]) for k in keys))
print('%-34s'%''+' '.join('%14s'%k for k in keys))
row('time',lambda q:'%.6g'%q['time']);row('total energy',lambda q:'%.12f'%q['E'])
row('max cell density',lambda q:'%.3f'%q['rho_max']);row('cells with density > 4',lambda q:q['n_rho_gt4']);row('cells with density > 3.5',lambda q:q['n_rho_gt3p5'])
row('max pressure',lambda q:'%.2f'%q['P_max'])
row('shell radial speed rms',lambda q:'%.3f'%q['vr_rms']);row('shell transverse speed rms',lambda q:'%.3f'%q['vt_rms'])
row('shell transverse KE / thermal',lambda q:'%.4f'%q['Ekin_t_over_Eth_shell'])
row('min generator spacing / h',lambda q:'%.4f'%q['min_sep_over_h']);row('pairs closer than 0.1 h',lambda q:q['n_pairs_lt_0p1h'])
print('shell-mean density in 8 radial bins (0.7..1.2 R):')
for k in keys:print('  %-12s'%k+' '.join('%6.3f'%v for v in res[k]['shell_density']))
print('within-bin rms of ln(density) / ln(entropy K):')
for k in keys:print('  %-12s'%k+' '.join('%5.3f/%5.3f'%v for v in res[k]['shell_scatter_lnrho_lnK']))
if 'riemann' in res:
    r0,P0,K0,i0=res['riemann']['_arrays']
    for k in keys:
        if k=='riemann':continue
        r1,P1,K1,i1=res[k]['_arrays'];assert np.array_equal(i0,i1)
        s=(r0>1.5)|(r1>1.5)
        print('%-12s same-ID shocked cells (%d): median |ln(rho/rho_R)| %.4f  rms %.4f ; rms ln(K/K_R) %.4f ; corr(ln rho ratio, ln K ratio) %.3f'%(k,s.sum(),np.median(np.abs(np.log(r1[s]/r0[s]))),np.sqrt(np.mean(np.log(r1[s]/r0[s])**2)),np.sqrt(np.mean(np.log(K1[s]/K0[s])**2)),np.corrcoef(np.log(r1[s]/r0[s]),np.log(K1[s]/K0[s]))[0,1]))
for k in keys:res[k].pop('_arrays')
json.dump(res,open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/sedov_compare_%s.json'%snap.replace('.l3d',''),'w'),indent=1)
