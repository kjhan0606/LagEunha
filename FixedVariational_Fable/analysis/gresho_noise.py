import os,sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gresho2d_compare.py')).read().split('runs={')[0])
import numpy as np
ref=branch.D/'common_gresho128_20261109_v1'
dirs={'riemann':Path(branch.js(ref/'t06/result.json')['checkpoint']).parent}
for a in sys.argv[1:]:k,d=a.split('=',1);dirs[k]=Path(d)
for k,d in dirs.items():
    out=[]
    for cp in sorted(d.glob('khout.*.dat'),key=lambda p:p.stat().st_mtime):
        z=read_state(cp);t=branch.stamp(cp);x=z[:,:2]-.5;r=np.linalg.norm(x,axis=1);u=x/np.maximum(r,1e-30)[:,None]
        if t<0.29:continue
        ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));vr=(z[:,2:4]*u).sum(1);vt=z[:,3]*u[:,0]-z[:,2]*u[:,1]
        zone=(r>.15)&(r<.4);b=np.digitize(r,np.linspace(0,.5,41));mean=np.bincount(b,weights=vt-ut,minlength=42)/np.maximum(np.bincount(b,minlength=42),1)
        out.append('%.2f: vr %.4f vt-noise %.4f mean-err %.4f'%(t,np.sqrt((vr[zone]**2).mean()),np.sqrt(((vt-ut-mean[b])[zone]**2).mean()),np.sqrt((mean[b][zone]**2).mean())))
    print(k,' | '.join(out))
