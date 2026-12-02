import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common');import lag3d_io
g=5/3
for f in sys.argv[1:]:
    d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d);b=m['box'];c=np.array([(b[0]+b[1])/2,(b[2]+b[3])/2,(b[4]+b[5])/2])
    x=np.c_[d['x'],d['y'],d['z']]-c;r=np.linalg.norm(x,axis=1);u=d['u']/d['mass'];P=(g-1)*rho*u;K=P/rho**g
    N=round(len(r)**(1/3));h=(b[1]-b[0])/N
    # initial lattice index distance from the three coordinate planes: ids are assumed lattice-ordered
    ids=d['id'].astype(np.int64);i0=ids%N;j0=(ids//N)%N;k0=ids//(N*N)
    def layer(q):return np.minimum(np.abs(q-(N/2-0.5)),1e9)-0.5   # 0 = first layer next to the plane
    lay=np.minimum(np.minimum(layer(i0),layer(j0)),layer(k0)).astype(int)
    t=float(m['time']);Rs=t/3;sel=(r>0.35*Rs)&(r<0.8*Rs)
    print(f.split('/')[-2],'t=%.2f  post-shock cells with 0.35<r/Rs<0.8: %d'%(t,sel.sum()))
    print('  initial layer from nearest coordinate plane:  n    rho     P/1e3   K*1e3 (exact 64, 21.33, 20.8)')
    for L in range(0,5):
        s=sel&(lay==L)
        if s.sum():print('  layer %d %28d %7.2f %8.3f %8.2f'%(L,s.sum(),rho[s].mean(),P[s].mean()/1e3,np.median(K[s])))
    s=sel&(lay>=5)
    if s.sum():print('  layer>=5 %26d %7.2f %8.3f %8.2f'%(s.sum(),rho[s].mean(),P[s].mean()/1e3,np.median(K[s])))
