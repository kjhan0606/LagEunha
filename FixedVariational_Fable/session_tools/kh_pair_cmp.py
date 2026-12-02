import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as K
from scipy.spatial import cKDTree
box=np.array([1.,2.]);n=256
g=np.stack(np.meshgrid((np.arange(n)+.5)/n,(np.arange(2*n)+.5)/n),-1).reshape(-1,2)
def f(p):
    a=K.state(p);tr=cKDTree(a[:,:2]%box,boxsize=box);_,i=tr.query(g);return (a[:,6]/a[:,8])[i],K.stamp(p),a
ra,ta,A=f(sys.argv[1])
for p in sys.argv[2:]:
    rb,tb,Bq=f(p);print('t=%.5f vs %.5f  density L1 difference %.4f %% of mean (rms %.4f)   total momentum x %.3e y %.3e (ref %.3e %.3e)  KE %.8f (ref %.8f)'%(tb,ta,100*np.mean(abs(ra-rb))/np.mean(ra),np.sqrt(np.mean((ra-rb)**2)),(Bq[:,6]*Bq[:,2]).sum(),(Bq[:,6]*Bq[:,3]).sum(),(A[:,6]*A[:,2]).sum(),(A[:,6]*A[:,3]).sum(),.5*(Bq[:,6]*(Bq[:,2]**2+Bq[:,3]**2)).sum(),.5*(A[:,6]*(A[:,2]**2+A[:,3]**2)).sum()))
