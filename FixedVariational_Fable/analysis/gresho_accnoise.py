import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
from scipy.spatial import cKDTree
def aex(x):
    d=x-.5;r=np.linalg.norm(d,axis=1);u=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));return -(u**2/np.maximum(r,1e-30)**2)[:,None]*d
for k,cp in runs.items():
    z=read_state(cp);x=z[:,:2];r=np.linalg.norm(x-.5,axis=1);zone=(r>.2)&(r<.375)
    da=z[:,4:6]-aex(x);u=(x-.5)/r[:,None];t=np.c_[-u[:,1],u[:,0]]
    d,j=cKDTree(x%1,boxsize=1.0).query(x%1,k=2);dm=d[:,1]/np.sqrt(z[:,8])
    P=(1.4-1)*z[:,7]/z[:,8];rho=z[:,6]/z[:,8]
    # pressure roughness: P minus radial-bin mean
    b=np.digitize(r,np.linspace(0,.5,41));pm=np.bincount(b,weights=P,minlength=42)/np.maximum(np.bincount(b,minlength=42),1)
    print('%-8s t=%.2f zone: rms|da| %.3f (radial %.3f tangential %.3f) ; far pairs dmin>.6h: %.3f ; close dmin<.4h: %.3f ; rms(P-<P>_r) %.2e rms(rho-1) %.2e'%(k,branch.stamp(cp),np.sqrt((da[zone]**2).sum(1).mean()),np.sqrt(((da*u).sum(1)[zone]**2).mean()),np.sqrt(((da*t).sum(1)[zone]**2).mean()),np.sqrt((da[zone&(dm>.6)]**2).sum(1).mean()),np.sqrt((da[zone&(dm<.4)]**2).sum(1).mean()) if (zone&(dm<.4)).any() else 0,np.sqrt(((P-pm[b])[zone]**2).mean()),np.sqrt(((rho-1)[zone]**2).mean())))
