import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('runs={')[0])
import numpy as np
ref=branch.D/'common_gresho128_20261109_v1'
dirs={'riemann':Path(branch.js(ref/'t06/result.json')['checkpoint']).parent}
for a in sys.argv[1:]:k,d=a.split('=',1);dirs[k]=Path(d)
for k,d in dirs.items():
    out=[]
    for cp in sorted(d.glob('khout.*.dat'),key=lambda p:p.stat().st_mtime):
        z=read_state(cp);t=branch.stamp(cp);r=np.linalg.norm(z[:,:2]-.5,axis=1);ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0))
        out.append('%.3f:%.5f'%(t,np.sum(z[:,6]*np.sum(z[:,2:4]**2,1))/np.sum(z[:,6]*ut**2)))
    print(k,d,' '.join(out))
