import sys, glob
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import final_density_maps as F
OUT=sys.argv[1]; RUN=F.RUN; C=F.C
def last(d,ext='khout'): return sorted(glob.glob(str(RUN/d/(ext+'.*.dat'))),key=F.ks.stamp)[-1]
sys.path.insert(0,C+'/Research/OriginalPVVariationalKH_20261119_v1/comparisons'); import kh_density as K
vi,ri=K.index(); rt=np.array(sorted(ri))
for t in (1.725,2.5):
    k=rt[np.argmin(abs(rt-t))]; b=K.raster(K.state(ri[k]),512)[0][:,:,0]
    ms=[K.raster(K.state(last('%s_khi_t%s'%(p,t))),512)[0][:,:,0] for p in ('final','kg')]
    fig,ax=plt.subplots(1,3,figsize=(14,8))
    for a,m,ti in zip(ax,ms+[b],['adopted (%.2f %%)'%(100*abs(ms[0]-b).sum()/b.sum()),'geometric kinematic metric (%.2f %%)'%(100*abs(ms[1]-b).sum()/b.sum()),'dynamic Riemann']):
        im=a.imshow(m,origin='lower',extent=(0,1,0,m.shape[0]/m.shape[1]),vmin=.9,vmax=2.1,interpolation='nearest'); a.set_title(ti)
    fig.colorbar(im,ax=ax.tolist(),shrink=.8,label='density'); fig.suptitle('Kelvin-Helmholtz (inviscid, 128x256), t = %.3f'%t)
    fig.savefig('%s/kh_kg_t%.3f.png'%(OUT,t),dpi=110,bbox_inches='tight'); plt.close(fig)
R=C+'/Research/OriginalPVVariationalRT_20261118_v1'; sys.path.insert(0,R); import riemann_density_comparison as KR
rr=KR.paper_riemann_outputs(); rtm=np.array(sorted(rr)); nx=256
xs=(np.arange(nx)+.5)*KR.box_width/nx; ys=(np.arange(2*nx)+.5)/(2*nx); grid=np.stack(np.meshgrid(xs,ys),axis=-1).reshape(-1,2)
fig,ax=plt.subplots(1,6,figsize=(17,6.6))
maps=[];tt=[]
for t in (3.0,4.0):
    k=rtm[np.argmin(abs(rtm-t))]; b=KR.density(KR.state(rr[k]),grid).reshape(2*nx,nx)
    for p,lab in (('final','adopted'),('kg','geometric')):
        mine=KR.outputs(sorted(Path(q) for q in glob.glob(str(RUN/('%s_rt_t%.1f'%(p,t))/'rtout.*.dat')))); tm=min(mine,key=lambda x:abs(x-t))
        a=KR.density(KR.state(mine[tm]),grid).reshape(2*nx,nx); maps.append(a); tt.append('%s t=%.0f (%.2f %%)'%(lab,t,100*abs(a-b).sum()/b.sum()))
    maps.append(b); tt.append('Riemann t=%.0f'%t)
for a,m,ti in zip(ax,maps,tt):
    im=a.imshow(m,origin='lower',extent=(0,KR.box_width,0,1),vmin=.9,vmax=2.1,interpolation='nearest'); a.set_title(ti,fontsize=9); a.set_xticks([])
fig.colorbar(im,ax=ax.tolist(),shrink=.8,label='density'); fig.suptitle('Rayleigh-Taylor: adopted / geometric kinematic metric / Riemann')
fig.savefig('%s/rt_kg.png'%OUT,dpi=110,bbox_inches='tight'); print('done')
