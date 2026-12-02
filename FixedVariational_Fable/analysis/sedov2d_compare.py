#!/usr/bin/env python3
"""2D 128^2 glass Sedov at t=0.1: Riemann reference vs variational runs (read-only).
Usage: sedov2d_compare.py name=rundir [name=rundir ...]"""
import os,sys,json
from pathlib import Path
CN=Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native')
sys.path.insert(0,str(CN.parents[3]/'VariationalSharedFaceEvolution_20261120_v1'));sys.path.insert(0,str(CN.parents[1]))
import branch
if not os.getenv('FACE_FIELD_RUNTIME'):
    rt=branch.js(branch.M/'material_finite_slack_20261107_v1/native_runtime_paths.json')
    os.execve(sys.executable,[sys.executable,'-B',__file__,*sys.argv[1:]],{**os.environ,**rt,'FACE_FIELD_RUNTIME':'1','OMP_NUM_THREADS':'2'})
import numpy as np
import subprocess,tempfile
from scipy.spatial import cKDTree
sys.path.insert(0,str(CN.parents[3]/'VariationalSharedFaceEvolution_20261120_v1'))
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
from sedov_exact import shock_radius,sedov_profile
def read_state(cp):
    with tempfile.TemporaryDirectory(dir='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis') as td:
        f=Path(td)/'output';subprocess.run([branch.M/'material_kh_stop_20261106_v1/extract_ids',cp,f],check=True,stdout=subprocess.DEVNULL)
        z=np.fromfile(f,'<f8').reshape(-1,13)
    return np.ascontiguousarray(z[np.argsort(z[:,12])])
def raster(z,L,wall,points):
    w=z[:,9]-z[:,9].max()
    shifts=[(i*L[0],j*L[1]) for i in (-1,0,1) for j in ((0,) if wall else (-1,0,1))]
    tree=cKDTree(np.vstack([z[:,:2]+s for s in shifts]))
    result=np.empty(len(points),np.int32)
    for a in range(0,len(points),2048):
        todo=np.arange(a,min(a+2048,len(points)));k=12
        while len(todo):
            d,index=tree.query(points[todo],k=k);ii=index[:,:-1]%len(z);v=d[:,:-1]**2-w[ii]
            best=v.argmin(axis=1);row=np.arange(len(todo));ok=d[:,-1]**2>v[row,best]
            result[todo[ok]]=ii[row[ok],best[ok]];todo=todo[~ok];k*=2
    return result
riemann=branch.D/'common_sedov_glass_refinement_20261109_v1/n128_seed42/run128'
initial=riemann/'khout.000001.dat';z0=read_state(initial)
g=float(np.float32(5/3));epoch=.1;R=shock_radius(epoch,gamma=g,j=2)
runs={'riemann':Path(branch.js(riemann/'result.json')['checkpoint']),
      'dynamic_orig':CN.parents[1]/'forest_kinetic_trace/runs/paper_standard_from_zero'}
for a in sys.argv[1:]:
    k,v=a.split('=',1);runs[k]=Path(v)
def dump(p):
    if p.is_file():return p
    c=[q for q in sorted(p.glob('khout.*.dat'),reverse=True) if q.stat().st_size==initial.stat().st_size and abs(branch.stamp(q)-epoch)<1e-12]
    return c[0] if c else None
side=768;axis=(np.arange(side)+.5)/side;X,Y=np.meshgrid(axis,axis);pts=np.c_[X.ravel(),Y.ravel()];S=np.hypot(X-.5,Y-.5).ravel()
rr=np.linspace(0,1.29*R,66);lab=np.digitize(S,rr)-1;keep=(lab>=0)&(lab<len(rr)-1);wts=np.bincount(lab[keep])
def rings(f):return np.bincount(lab[keep],weights=f[keep])/wts
tr=np.linspace(0,R*(1-1e-10),4097);ri,_,pi,_=sedov_profile(tr,epoch,gamma=g,j=2,p0=1e-6)
th=[rings(np.where(S<R,np.interp(S,tr,ri),1.)),rings(np.where(S<R,np.interp(S,tr,pi),1e-6))]
shell=(S>=.75*R)&(S<1.2*R);band=(S>=.9*R)&(S<1.05*R)
ang=np.arctan2(Y.ravel()-.5,X.ravel()-.5);sec=((ang+np.pi)/(2*np.pi)*128).astype(int)%128
out={};maps={}
for k,p in runs.items():
    d=dump(p)
    if d is None:print(k,'no t=0.1 dump in',p);continue
    z=read_state(d);rho=z[:,6]/z[:,8];P=(g-1)*z[:,7]/z[:,8]
    idx=raster(z,[1.,1.],False,pts);m=np.stack([rho[idx],P[idx]]);maps[k]=m
    c=[rings(q) for q in m]
    x=z[:,:2]-.5;r=np.linalg.norm(x,axis=1);e=x/np.maximum(r[:,None],1e-30);v=z[:,2:4];vr=(v*e).sum(1);vt=v[:,0]*(-e[:,1])+v[:,1]*e[:,0]
    sh=(r>.75*R)&(r<1.2*R)
    secmean=np.bincount(sec[band],weights=m[0][band],minlength=128)/np.maximum(np.bincount(sec[band],minlength=128),1)
    E=float((z[:,7]+.5*z[:,6]*(v*v).sum(1)).sum())
    out[k]=dict(dump=str(d),E=E,peak_cell_density=float(rho.max()),cells_rho_gt_4=int((rho>4).sum()),
        radial_density_L1_vs_theory=float(np.sum(abs(c[0]-th[0])*wts)/np.sum(th[0]*wts)),
        radial_pressure_L1_vs_theory=float(np.sum(abs(c[1]-th[1])*wts)/np.sum(th[1]*wts)),
        ring_peak_density=float(c[0][(rr[:-1]>.7*R)&(rr[:-1]<1.18*R)].max()),
        shell_transverse_speed_rms=float(np.sqrt(np.average(vt[sh]**2,weights=z[sh,8]))),
        shell_radial_speed_rms=float(np.sqrt(np.average(vr[sh]**2,weights=z[sh,8]))),
        sector_density_scatter_0p9_1p05R=float(np.std(secmean)/np.mean(secmean)))
for k in out:
    out[k]['shell_spatial_L1_vs_riemann_rho_P']=[float(np.sum(abs(maps[k][q][shell]-maps['riemann'][q][shell]))/np.sum(abs(maps['riemann'][q][shell]))) for q in (0,1)] if 'riemann' in maps else None
keys=list(out);fmt=lambda v:('%.4g'%v) if isinstance(v,float) else str(v)
for f in ['E','peak_cell_density','cells_rho_gt_4','ring_peak_density','radial_density_L1_vs_theory','radial_pressure_L1_vs_theory','shell_spatial_L1_vs_riemann_rho_P','shell_radial_speed_rms','shell_transverse_speed_rms','sector_density_scatter_0p9_1p05R']:
    print('%-36s'%f+' '.join('%22s'%(fmt(out[k][f]) if not isinstance(out[k][f],list) else '/'.join('%.3f'%x for x in out[k][f])) for k in keys))
print(' '*36+' '.join('%22s'%k for k in keys))
json.dump(out,open('/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis/sedov2d_compare.json','w'),indent=1)
