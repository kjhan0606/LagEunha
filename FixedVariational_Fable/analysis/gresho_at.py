'''Gresho summary line (same columns as gresho_matrix.py) for explicit snapshot files, so that runs still in
progress can be compared at the same output time. Usage: gresho_at.py name=dir:k ...  (k = index of the
snapshot in step order, e.g. 2 = first regular dump after a restart: khout.000001, khout.000200, dump...)'''
import sys,os,glob,subprocess,tempfile,numpy as np
from scipy.spatial import cKDTree
X='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_kh_stop_20261106_v1/extract_ids'
def rd(p):
    with tempfile.TemporaryDirectory(dir='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis') as td:
        f=td+'/o';subprocess.run([X,p,f],check=True,stdout=subprocess.DEVNULL);z=np.fromfile(f,'<f8').reshape(-1,13)
    return z[np.argsort(z[:,12])]
print('%-22s %-14s %7s %8s | %7s %7s %7s | %6s %6s | %5s %5s %6s'%('run','snapshot','L1 %','KE/KE0','vr','vt-ns','mean','acc','accCl','dmin','p1','n<.3h'))
for a in sys.argv[1:]:
    k,d=a.split('=',1);d,ix=d.rsplit(':',1);cps=sorted(glob.glob(d+'/khout.*.dat'))
    if int(ix)>=len(cps):print('%-22s (no snapshot %s yet)'%(k,ix));continue
    cp=cps[int(ix)];z=rd(cp);x=z[:,:2];dd=x-.5;r=np.linalg.norm(dd,axis=1);u=dd/np.maximum(r,1e-30)[:,None];tt=np.c_[-u[:,1],u[:,0]]
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));m=z[:,6];v=z[:,2:4];vr=(v*u).sum(1);vt=(v*tt).sum(1)
    L1=np.sum(m*np.linalg.norm(v-ut[:,None]*tt,axis=1))/np.sum(m*ut);KE=np.sum(m*(v**2).sum(1))/np.sum(m*ut**2)
    zone=(r>.15)&(r<.4);b=np.digitize(r,np.linspace(0,.5,41));mean=np.bincount(b,weights=vt-ut,minlength=42)/np.maximum(np.bincount(b,minlength=42),1)
    sz=(r>.2)&(r<.375);da=z[:,4:6]+(ut**2/np.maximum(r,1e-30))[:,None]*u
    q,j=cKDTree(x%1,boxsize=1.0).query(x%1,k=2);dm=q[:,1]/np.sqrt(z[:,8]);cl=sz&(dm<.4)
    print('%-22s %-14s %7.3f %8.5f | %7.4f %7.4f %7.4f | %6.2f %6.2f | %5.3f %5.3f %6d'%(k,os.path.basename(cp)[6:12],100*L1,KE,np.sqrt((vr[zone]**2).mean()),np.sqrt(((vt-ut-mean[b])[zone]**2).mean()),np.sqrt((mean[b][zone]**2).mean()),
        np.sqrt((da[sz]**2).sum(1).mean()),np.sqrt((da[cl]**2).sum(1).mean()) if cl.any() else 0,dm[sz].min(),np.percentile(dm[sz],1),(dm[sz]<.3).sum()))
