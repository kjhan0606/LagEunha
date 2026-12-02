import sys,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io,sedov_exact
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
runs=[a.split('=',1) for a in sys.argv[2:]]
fig,ax=plt.subplots(1,len(runs),figsize=(3.3*len(runs),3.4),sharey=True);g=5/3
for a,(k,f) in zip(ax,runs):
    d,m=lag3d_io.read_l3d(f);rho=lag3d_io.density(d);x=np.c_[d['x'],d['y'],d['z']]-.5;r=np.linalg.norm(x,axis=1);t=float(m['time'])
    rr=np.linspace(1e-4,0.2,600);ra=sedov_exact.sedov_profile(rr,t,g,1.0,1.0,0.0)[0]
    s=r<0.2;a.plot(r[s],rho[s],'.',ms=1.2,alpha=.35,color='C0',rasterized=True);a.plot(rr,ra,'k-',lw=1)
    a.axhline(4,color='r',lw=.6,ls=':');a.set_title('%s\ncells rho>4: %d, max %.1f'%(k,(rho>4).sum(),rho.max()),fontsize=9);a.set_xlabel('r');a.set_xlim(0.04,0.16);a.set_ylim(0,6)
ax[0].set_ylabel('cell density');fig.suptitle('3D Sedov 64^3, t=0.002: every cell (dots) against the exact solution (line); dotted line = strong-shock limit',y=1.10)
fig.savefig(sys.argv[1],dpi=110,bbox_inches='tight');print('saved',sys.argv[1])
