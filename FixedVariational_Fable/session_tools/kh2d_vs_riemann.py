import sys,glob,json,numpy as np
from pathlib import Path
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalKH_20261119_v1/comparisons'
sys.path.insert(0,C);import kh_density as K
vi,ri=K.index();rt=np.array(sorted(ri));gi=K.gizmo_index();gt=np.array(sorted(gi)) if gi else np.array([])
cache={}
def rfield(t):
    if t not in cache:cache[t]=K.raster(K.state(ri[t]),384)[0]
    return cache[t]
def l1(a,b):return np.sum(abs(a[:,:,0]-b[:,:,0]))/np.sum(b[:,:,0])
names=[a.split('=')[0] for a in sys.argv[1:]]
rows={}
for a in sys.argv[1:]:
    n,d=a.split('=')
    for t,f in sorted(K.outputs(sorted(Path(d).glob('khout.*.dat'))).items()):
        k=rt[np.argmin(abs(rt-t))]
        if abs(k-t)>2e-4 or t==0:continue
        z=K.state(f);fa=K.raster(z,384)[0];b=rfield(k)
        rho=z[:,6]/z[:,8]
        rows.setdefault(round(t,4),{})[n]=(l1(fa,b),float(np.sqrt(np.average(np.sum((fa[:,:,1:]-b[:,:,1:])**2,axis=2),weights=b[:,:,0]))),rho.min(),rho.max())
for t in sorted(rows):
    v=rows[t]
    if 'archived_var' not in v and min(vi,key=lambda x:abs(x-t)) and abs(min(vi,key=lambda x:abs(x-t))-t)<2e-4:
        tv=min(vi,key=lambda x:abs(x-t));fa=K.raster(K.state(vi[tv]),384)[0];b=rfield(rt[np.argmin(abs(rt-t))]);v['archived_var']=(l1(fa,b),0,0,0)
print('t      '+''.join('%-34s'%n for n in names+['archived_var']))
for t in sorted(rows):
    print('%6.3f '%t+''.join(('L1 %.4f%% dv %.4f rho[%.3f,%.3f] '%(100*rows[t][n][0],rows[t][n][1],rows[t][n][2],rows[t][n][3])).ljust(34) if n in rows[t] else ' '*34 for n in names+['archived_var']))
