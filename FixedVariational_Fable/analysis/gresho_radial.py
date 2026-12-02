import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('def E(z)')[0])
import numpy as np
bins=np.linspace(0,.5,11)
for k,cp in runs.items():
    z=read_state(cp);d=z[:,:2]-.5;r=np.linalg.norm(d,axis=1);unit=d/np.maximum(r,1e-30)[:,None]
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));vt=z[:,3]*unit[:,0]-z[:,2]*unit[:,1];m=z[:,6]
    b=np.digitize(r,bins)-1;row=[]
    for i in range(10):
        s=b==i;row.append('%+.4f'%(np.sum(m[s]*(vt[s]-ut[s]))/max(np.sum(m[s]),1e-30)))
    print('%-9s'%k,' '.join(row))
print('bins r:',' '.join('%.2f'%x for x in bins[:-1]))
