#!/usr/bin/env python3
"""3D Sedov, same IC: dynamic Riemann reference vs dynamic variational at equal times.
usage: sedov3d_pair_compare.py <riemann dir> <variational dir> <ic.l3d> <out dir> t1 t2 ...
Finds in each directory the snapshot whose time matches; runs the project's analyze.py
(exact-profile score) and adds shell measures (0.7-1.2 of the exact shock radius)."""
import sys,os,glob,json,subprocess,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io
rd,vd,ic,out=sys.argv[1:5];times=[float(t) for t in sys.argv[5:]];os.makedirs(out,exist_ok=True)
def find(d,t):
    for s in sorted(glob.glob(d+'/snap_*.l3d')):
        _,m=lag3d_io.read_l3d(s)
        if abs(m['time']-t)<1e-9:return s
    return None
def shell(s,Rs):
    d,m=lag3d_io.read_l3d(s);g=m['gamma'];rho=lag3d_io.density(d)
    x=np.c_[d['x'],d['y'],d['z']];th=d['mass']*d['u'];c=np.average(x,axis=0,weights=th)
    r=x-c;rr=np.linalg.norm(r,axis=1);v=np.c_[d['vx'],d['vy'],d['vz']]
    vr=np.einsum('ij,ij->i',v,r)/np.maximum(rr,1e-30);vt2=np.maximum((v**2).sum(1)-vr**2,0)
    sh=(rr>=.7*Rs)&(rr<1.2*Rs)
    o=np.argsort(d['id'])
    return dict(max_rho=float(rho.max()),n4=int((rho>4).sum()),n35=int((rho>3.5).sum()),
        kt=float(.5*np.sum(d['mass'][sh]*vt2[sh])/np.sum(th[sh])),
        vr_rms=float(np.sqrt(np.average(vr[sh]**2,weights=d['mass'][sh]))),
        E=float(np.sum(th+.5*d['mass']*(v**2).sum(1)))),rho[o],rr[o]
print('%-7s %-11s %7s %7s %7s %7s %7s %6s %6s %8s'%('t','code','L1_rho','peak','R/Ran','aniso','maxrho','n>4','n>3.5','KEt/Eth'))
for t in times:
    keep={}
    for name,d in (('riemann',rd),('variational',vd)):
        s=find(d,t)
        if not s:print(t,name,'missing');continue
        o='%s/%s_t%.4f'%(out,name,t)
        subprocess.run([sys.executable,C+'/Exam/Tests3D/Sedov3D/analyze.py','--snap',s,'--ic',ic,'-o',o],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=dict(os.environ,MPLBACKEND='Agg'))
        j=json.load(open(o+'_summary.json'))
        Ran=j.get('R_an') or j.get('R_analytic');Rm=j.get('R_meas') or j.get('R_peak') or j.get('R_shock')
        q,rho,rr=shell(s,Ran);keep[name]=(rho,rr,Ran)
        print('%-7.4f %-11s %7.4f %7.3f %7.3f %7.3f %7.2f %6d %6d %8.4f'%(t,name,j['L1_rho'],j['rho_peak'],(Rm/Ran if Rm and Ran else float('nan')),j['aniso'],q['max_rho'],q['n4'],q['n35'],q['kt']),flush=True)
    if len(keep)==2:
        a,ra,Ran=keep['riemann'];b,rb,_=keep['variational'];m=(ra<1.2*Ran)|(rb<1.2*Ran)
        print('        same-ID cells inside 1.2 R: rms ln(rho_var/rho_riemann) = %.3f, mean = %+.3f'%(np.sqrt(np.mean(np.log(b[m]/a[m])**2)),np.mean(np.log(b[m]/a[m]))))
