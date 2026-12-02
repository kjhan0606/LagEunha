import sys,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common');import lag3d_io
g=5/3
for f in sys.argv[1:]:
    d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d);b=m['box'];c=np.array([(b[0]+b[1])/2,(b[2]+b[3])/2,(b[4]+b[5])/2])
    x=np.c_[d['x'],d['y'],d['z']]-c;r=np.linalg.norm(x,axis=1);names=list(d.keys())
    mk=[k for k in names if k in ('mass','m')][0];ek=[k for k in names if k in ('ie','u','U','e')][0];u=d[ek]/d[mk];P=(g-1)*rho*u;K=P/rho**g
    t=float(m['time']);print(f.split('/')[-2],'t=%.2f'%t,'fields',[n for n in names][:12])
    o=np.argsort(r)
    for a,bb in [(0,8),(8,64),(64,216),(216,512),(512,1000),(1000,2000),(2000,4000)]:
        s=o[a:bb];print('  cells %5d-%5d  r=%.3f..%.3f  rho=%7.2f  u=%.3f  P=%7.3f  K=%.4f  (exact post-shock rho 64, u 0.5, P 21.33, K 0.0208)'%(a,bb,r[s].min(),r[s].max(),rho[s].mean(),u[s].mean(),P[s].mean(),np.median(K[s])))
