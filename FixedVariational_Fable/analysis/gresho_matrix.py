'''One-line summary per Gresho run at its last snapshot: velocity L1, KE/KE0, shear-zone noise, acceleration noise, pair distances.
Usage: gresho_matrix.py name=rundir ...   (Riemann reference always first)'''
import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
from scipy.spatial import cKDTree
print('%-16s %5s %7s %8s | %7s %7s %7s | %6s %6s | %5s %5s %6s'%('run','t','L1 %','KE/KE0','vr','vt-ns','mean','acc','accCl','dmin','p1','n<.3h'))
for k,cp in runs.items():
    z=read_state(cp);t=branch.stamp(cp);x=z[:,:2];d=x-.5;r=np.linalg.norm(d,axis=1);u=d/np.maximum(r,1e-30)[:,None];tt=np.c_[-u[:,1],u[:,0]]
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));m=z[:,6];v=z[:,2:4];vr=(v*u).sum(1);vt=(v*tt).sum(1)
    L1=np.sum(m*np.linalg.norm(v-ut[:,None]*tt,axis=1))/np.sum(m*ut);KE=np.sum(m*(v**2).sum(1))/np.sum(m*ut**2)
    zone=(r>.15)&(r<.4);b=np.digitize(r,np.linspace(0,.5,41));mean=np.bincount(b,weights=vt-ut,minlength=42)/np.maximum(np.bincount(b,minlength=42),1)
    sz=(r>.2)&(r<.375);da=z[:,4:6]+(ut**2/np.maximum(r,1e-30))[:,None]*u
    dd,j=cKDTree(x%1,boxsize=1.0).query(x%1,k=2);dm=dd[:,1]/np.sqrt(z[:,8])
    cl=sz&(dm<.4)
    print('%-16s %5.2f %7.3f %8.5f | %7.4f %7.4f %7.4f | %6.2f %6.2f | %5.3f %5.3f %6d'%(k,t,100*L1,KE,np.sqrt((vr[zone]**2).mean()),np.sqrt(((vt-ut-mean[b])[zone]**2).mean()),np.sqrt((mean[b][zone]**2).mean()),
        np.sqrt((da[sz]**2).sum(1).mean()),np.sqrt((da[cl]**2).sum(1).mean()) if cl.any() else 0,dm[sz].min(),np.percentile(dm[sz],1),(dm[sz]<.3).sum()))
