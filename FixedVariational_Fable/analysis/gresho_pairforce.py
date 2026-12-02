'''Relative acceleration of nearest-neighbour pairs in the Gresho shear zone, minus the exact
centripetal field, projected on the pair axis (positive = repulsion) and on the tangent, binned by d/h.'''
import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
from scipy.spatial import cKDTree
def aex(x):
    d=x-.5;r=np.linalg.norm(d,axis=1);u=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));return -(u**2/np.maximum(r,1e-30)**2)[:,None]*d
bins=[0,.2,.3,.35,.4,.5,.6,.8,2]
for k,cp in runs.items():
    z=read_state(cp);x=z[:,:2]%1.0;r=np.linalg.norm(z[:,:2]-.5,axis=1);zone=(r>.2)&(r<.375)
    d,j=cKDTree(x,boxsize=1.0).query(x,k=2);j=j[:,1];dm=d[:,1]/np.sqrt(z[:,8])
    rv=x[j]-x;rv-=np.round(rv);n=rv/np.linalg.norm(rv,axis=1)[:,None];t=np.c_[-n[:,1],n[:,0]]
    da=(z[j,4:6]-aex(z[j,:2]))-(z[:,4:6]-aex(z[:,:2]));dv=z[j,2:4]-z[:,2:4]
    an=(da*n).sum(1);at=(da*t).sum(1);vn=(dv*n).sum(1)
    out=[]
    for a,b in zip(bins[:-1],bins[1:]):
        s=zone&(dm>=a)&(dm<b)
        if s.sum()>3:out.append('[%.2f,%.2f) n=%d <an>=%+.2f rms an=%.2f rms at=%.2f <an|closing>=%+.2f'%(a,b,s.sum(),an[s].mean(),np.sqrt((an[s]**2).mean()),np.sqrt((at[s]**2).mean()),an[s&(vn<0)].mean() if (s&(vn<0)).any() else 0))
    print(k,'t=%.2f'%branch.stamp(cp));print('  '+'\n  '.join(out))
    g=1.4
    for a,b in ((.2,.35),(.35,.5),(.5,.8)):
        s=zone&(dm>=a)&(dm<b)
        if s.sum()>10:
            c=np.sqrt(g*(g-1)*z[s,7]/z[s,6]);hh=np.sqrt(z[s,8])
            sl=np.polyfit(vn[s],an[s],1)[0];cc=np.corrcoef(vn[s],an[s])[0,1]
            print('   d/h[%.2f,%.2f): rms vn=%.4f  slope d(an)/d(vn)=%.0f corr=%.2f ; full-closing AV slope for A=h: %.0f'%(a,b,np.sqrt((vn[s]**2).mean()),sl,cc,-(c/hh).mean()))
