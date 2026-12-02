import os,sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
exec(src.split('riemann=branch.D')[0])
import numpy as np
riemann=branch.D/'common_sedov_glass_refinement_20261109_v1/n128_seed42/run128'
runs={'riemann':Path(branch.js(riemann/'result.json')['checkpoint'])}
for a in sys.argv[1:]:
    k,d=a.split('=',1);runs[k]=sorted(Path(d).glob('khout.*.dat'),key=lambda p:p.stat().st_mtime)[-1]
z0=read_state(riemann/'khout.000001.dat');g=5/3
r0=np.linalg.norm(z0[:,:2]-.5,axis=1)
for k,cp in runs.items():
    z=read_state(cp);rho=z[:,6]/z[:,8];P=(g-1)*z[:,7]/z[:,8];s=np.log(P/rho**g);r=np.linalg.norm(z[:,:2]-.5,axis=1)
    hot=rho>4
    shell=(r>.9*r[hot].mean())&(r<1.1*r[hot].mean()) if hot.any() else rho>3
    print(k,'n>4',hot.sum(),'r0(hot) %.3f-%.3f'%(r0[hot].min(),r0[hot].max()) if hot.any() else '',
      'shell s mean %.3f  hot s %.3f  P hot/shell %.3f'%(s[shell].mean(),s[hot].mean() if hot.any() else 0,(P[hot].mean()/P[shell].mean()) if hot.any() else 0),
      'W hot %.3g shell %.3g |W| %.3g'%(z[hot,9].mean() if hot.any() else 0,z[shell,9].mean(),np.abs(z[shell,9]).mean()))
    # initial radius histogram of hot cells
    if hot.any():print('   r0 hist',np.histogram(r0[hot],bins=np.linspace(0,.5,11))[0])
