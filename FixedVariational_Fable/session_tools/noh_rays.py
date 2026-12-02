import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common');import lag3d_io
g=5/3;f=sys.argv[1]
d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d);b=m['box'];c=np.array([(b[0]+b[1])/2,(b[2]+b[3])/2,(b[4]+b[5])/2])
x=np.c_[d['x'],d['y'],d['z']]-c;r=np.linalg.norm(x,axis=1);v=np.c_[d['vx'],d['vy'],d['vz']];vr=(v*x).sum(1)/np.maximum(r,1e-30)
u=d['u']/d['mass'];P=(g-1)*rho*u
try:
    W=np.fromfile(f.replace('.l3d','.weights'));W=W[:len(r)] if len(W)>=len(r) else None
except Exception:W=None
dirs={'axis (1,0,0)':np.array([1,0,0.]),'face diag (1,1,0)':np.array([1,1,0.])/2**.5,'body diag (1,1,1)':np.array([1,1,1.])/3**.5}
h=(b[1]-b[0])/round(len(r)**(1/3))
print('t=%.2f h=%.4f  exact shock radius %.3f'%(m['time'],h,m['time']/3))
for k,n in dirs.items():
    # all symmetry-equivalent directions: use |components| sorted
    xs=np.sort(np.abs(x),axis=1)[:,::-1];ns=np.sort(np.abs(n))[::-1]
    along=xs@ns;perp=np.sqrt(np.maximum(r*r-along*along,0));sel=(perp<0.75*h)&(r<0.6)
    o=np.argsort(r[sel]);rr=r[sel][o];bins=np.arange(0,0.61,h)
    print(k,'(cells within 0.75 h of the ray, all equivalent rays)')
    print('   r      n   rho    vr      P/1e3')
    for a,bb in zip(bins[:-1],bins[1:]):
        s=(rr>=a)&(rr<bb)
        if s.sum():print('  %.3f %4d %6.2f %6.3f %8.3f'%(.5*(a+bb),s.sum(),rho[sel][o][s].mean(),vr[sel][o][s].mean(),P[sel][o][s].mean()/1e3))
