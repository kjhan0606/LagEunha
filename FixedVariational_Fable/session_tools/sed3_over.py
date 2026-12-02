import sys,numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common');import lag3d_io
g=5/3
for f in sys.argv[1:]:
    d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d);b=m['box'];L=b[1]-b[0];c=np.array([(b[0]+b[1])/2]*3)
    x=np.c_[d['x'],d['y'],d['z']];r=np.linalg.norm(x-c,axis=1);u=d['u']/d['mass'];P=(g-1)*rho*u;K=P/rho**g
    v=np.c_[d['vx'],d['vy'],d['vz']];h=L/round(len(r)**(1/3))
    hot=rho>1.5;Rs=np.percentile(r[hot],95);shell=(r>0.8*Rs)&(r<1.02*Rs)&(rho>2)
    over=rho>4
    W=None
    try:
        W=np.fromfile(f.replace('.l3d','.weights'))
        W=W[:len(r)] if len(W)>=len(r) else None
    except Exception:pass
    tree=cKDTree(x%L,boxsize=L);dd,ii=tree.query(x[over]%L,k=13)
    print(f.split('/')[-2],'t=%.4f Rs=%.3f (%.1f cells)  shell(rho>2) %d  over-dense %d'%(m['time'],Rs,Rs/h,shell.sum(),over.sum()))
    print('  over-dense: r/Rs %.3f..%.3f  median P/P_shellmed %.2f  median K/K_shellmed %.3f  median rho %.2f'%(r[over].min()/Rs,r[over].max()/Rs,np.median(P[over])/np.median(P[shell]),np.median(K[over])/np.median(K[shell]),np.median(rho[over])))
    nb=ii[:,1:];print('  their 12 nearest neighbours: median rho %.2f  median K/K_over %.2f  nearest-neighbour distance/h: over %.3f  shell %.3f'%(np.median(rho[nb]),np.median(K[nb]/K[over][:,None]),np.median(dd[:,1])/h,np.median(tree.query(x[shell]%L,k=2)[0][:,1])/h))
    if W is not None:print('  weight minus mean weight of 12 neighbours, in h^2: over %.3f (median), shell cells %.3f'%(np.median(W[over]-W[nb].mean(1))/h**2,np.median(W[shell]-W[tree.query(x[shell]%L,k=13)[1][:,1:]].mean(1))/h**2))
    vol=d['mass']/rho;print('  volume/h^3: over %.3f  shell %.3f ; mass ratio over/shell %.3f'%(np.median(vol[over])/h**3,np.median(vol[shell])/h**3,np.median(d['mass'][over])/np.median(d['mass'][shell])))
