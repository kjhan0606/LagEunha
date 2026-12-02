'''2D Sedov t=0.1 shell entropy diagnostics (Fable audit 2026-11-26): mean-state s vs theory, per-cell sd of s at fixed r.
Usage: sedov2d_scatter.py name=rundir ...'''
import sys,subprocess,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
from sedov_exact import shock_radius,sedov_profile
import tempfile,os,glob
S=tempfile.mkdtemp(dir='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
X='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_kh_stop_20261106_v1/extract_ids'
F='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
runs={'riemann':'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_pressure_acceleration_20261107_v1/common_sedov_glass_refinement_20261109_v1/n128_seed42/run128/khout.001709.dat'}
for a_ in sys.argv[1:]:
    k_,d_=a_.split('=',1);runs[k_]=sorted(glob.glob(d_+'/khout.*.dat'),key=os.path.getmtime)[-1]
g=float(np.float32(5/3));t=.1;R=shock_radius(t,gamma=g,j=2)
tr=np.linspace(1e-4*R,R*(1-1e-10),8193);ri,vi,pi=sedov_profile(tr,t,gamma=g,j=2,p0=1e-6)[:3]
sth=np.log(pi/ri**g)
print('R',R,'theory s at shock',sth[-1],'at .9R',np.interp(.9*R,tr,sth),'at .75R',np.interp(.75*R,tr,sth))
for k,p in runs.items():
    f=S+'/'+k+'.bin';subprocess.run([X,p,f],check=True,stdout=subprocess.DEVNULL)
    z=np.fromfile(f,'<f8').reshape(-1,13)
    m=z[:,6];U=z[:,7];V=z[:,8];rho=m/V;P=(g-1)*U/V;s=np.log(P/rho**g)
    x=z[:,:2]-.5;r=np.hypot(x[:,0],x[:,1]);e=x/np.maximum(r[:,None],1e-30);v=z[:,2:4];vr=(v*e).sum(1);vt=v[:,0]*(-e[:,1])+v[:,1]*e[:,0]
    print('==',k,'N',len(z),'Etot',(U+.5*m*(v*v).sum(1)).sum(),'Eth',U.sum(),'Ekin',(.5*m*(v*v).sum(1)).sum(),'Ekin_t',(.5*m*vt*vt).sum())
    for lo,hi in ((.75,.9),(.9,.97)):
        q=(r>=lo*R)&(r<hi*R)
        nb=max(4,int((hi-lo)*R*128/0.5));b=np.minimum(((r[q]-lo*R)/((hi-lo)*R)*nb).astype(int),nb-1)
        def res(a,w=None):
            w=m[q] if w is None else w
            mu=np.bincount(b,weights=a*w,minlength=nb)/np.maximum(np.bincount(b,weights=w,minlength=nb),1e-300);return a-mu[b]
        lr=res(np.log(rho[q]));lp=res(np.log(P[q]));ds=res(s[q]);dvr=res(vr[q])
        w=m[q]/m[q].sum()
        st=np.where(r[q]<R,np.interp(r[q],tr,sth),np.log(1e-6))
        # entropy of the bin-mean state: ln(<P>_V / <rho>^g) with volume means
        Pm=(P[q]*V[q]).sum()/V[q].sum();rm=m[q].sum()/V[q].sum()
        print(' band %.2f-%.2f n=%d  <s>_m=%.4f theory<s>=%.4f  s(meanstate)=%.4f | sd lnrho=%.4f sd lnP=%.4f sd s=%.4f corr(s,lnrho)=%.3f | KE_t/Eth=%.4f KE_dvr/Eth=%.4f | rho>4:%d max %.2f'%(lo,hi,q.sum(),
          (w*s[q]).sum(),(w*st).sum(),np.log(Pm/rm**g),np.sqrt((w*lr*lr).sum()),np.sqrt((w*lp*lp).sum()),np.sqrt((w*ds*ds).sum()),
          (w*ds*lr).sum()/np.sqrt((w*ds*ds).sum()*(w*lr*lr).sum()),(.5*m[q]*vt[q]**2).sum()/U[q].sum(),(.5*m[q]*dvr**2).sum()/U[q].sum(),(rho[q]>4).sum(),rho[q].max()))
    hot=rho>4
    print(' rho>4 cells: n=%d r/R range %.3f-%.3f, mean s=%.3f, theory s at their r=%.3f, mean P=%.3f theory P=%.3f'%(hot.sum(),r[hot].min()/R,r[hot].max()/R,s[hot].mean(),np.interp(np.minimum(r[hot],R*.9999),tr,sth).mean(),P[hot].mean(),np.interp(np.minimum(r[hot],R*.9999),tr,pi).mean()))
    # mass (Lagrangian) coordinate comparison: sort by r, cumulative mass -> theory s at same enclosed mass
    o=np.argsort(r);cm=np.cumsum(m[o]);mt=np.concatenate([[0],np.cumsum(.5*(ri[1:]*tr[1:]+ri[:-1]*tr[:-1])*2*np.pi*np.diff(tr))])
    sl=np.interp(cm,mt,sth,right=np.nan);Mtot=mt[-1]
    for a,bq in ((.3,.6),(.6,.85),(.85,.97)):
        q=(cm>=a*Mtot)&(cm<bq*Mtot);print('  mass frac %.2f-%.2f: <s>=%.4f theory=%.4f'%(a,bq,np.average(s[o][q],weights=m[o][q]),np.nanmean(sl[q])))

import shutil;shutil.rmtree(S)
