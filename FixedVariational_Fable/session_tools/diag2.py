import sys,numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
from sedov_exact import shock_radius,sedov_profile
S=sys.argv[1];g=float(np.float32(5/3));t=.1;R=shock_radius(t,gamma=g,j=2)
tr=np.linspace(1e-5*R,R*(1-1e-10),20001);ri,vi,pi=sedov_profile(tr,t,gamma=g,j=2,p0=1e-6)[:3]
w=2*np.pi*tr;ke=np.trapz(.5*ri*vi*vi*w,tr);th=np.trapz(pi/(g-1)*w,tr);print('theory Ekin/E',ke/(ke+th),'E',ke+th)
for k in ('riemann','v7','LN'):
    z=np.fromfile(S+'/'+k+'.bin','<f8').reshape(-1,13)
    m=z[:,6];U=z[:,7];V=z[:,8];rho=m/V;P=(g-1)*U/V;s=np.log(P/rho**g)
    x=z[:,:2]-.5;r=np.hypot(x[:,0],x[:,1])
    q=(r>=.75*R)&(r<.96*R);idx=np.where(q)[0]
    # local residual: s minus mean of ~24 nearest cells' linear fit in r
    c=np.polyfit(r[q],s[q],5);ds=s[q]-np.polyval(c,r[q])
    c2=np.polyfit(r[q],np.log(m[q]),1);lm=np.log(m[q])-np.log(m[q]).mean()
    tree=cKDTree(x[q]);d,ii=tree.query(x[q],k=7)
    nn=ds[ii[:,1]];nbmean=ds[ii[:,1:]].mean(1)
    e=x[q]/r[q][:,None];dx=x[q][ii[:,1]]-x[q];rad=np.abs((dx*e).sum(1))/np.maximum(d[:,1],1e-30)
    cr=lambda a,b:np.corrcoef(a,b)[0,1]
    print('%-8s sd(ds)=%.3f  corr(ds,ln m)=%.3f sd(ln m)=%.3f | corr with nearest nbr=%.3f (radial nbr %.3f, tangential nbr %.3f) corr with mean of 6 nbrs=%.3f | skew=%.2f  p1,p5,p50,p95,p99=%s  nn dist/h min,med=%.3f %.3f'%(k,ds.std(),cr(ds,lm),lm.std(),cr(ds,nn),cr(ds[rad>.8],nn[rad>.8]),cr(ds[rad<.4],nn[rad<.4]),cr(ds,nbmean),((ds-ds.mean())**3).mean()/ds.std()**3,np.round(np.percentile(ds,[1,5,50,95,99]),3),(d[:,1]/np.sqrt(V[q])).min(),np.median(d[:,1]/np.sqrt(V[q]))))
    print('         corr(ds, nn-dist/h)=%.3f  corr(ds, ln(V/Vnbrmean))=%.3f'%(cr(ds,d[:,1]/np.sqrt(V[q])),cr(ds,np.log(V[q]/V[q][ii[:,1:]].mean(1)))))
