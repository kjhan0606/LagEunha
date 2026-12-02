#!/usr/bin/env python3
"""2D Gresho 128^2 at t=0.6: Riemann reference vs variational runs, metric as certified_native/gresho/compare.py.
Usage: gresho2d_compare.py name=rundir [...]  (read-only)"""
import os,sys,re,glob
from pathlib import Path
CN=Path('/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/VariationalGeometricSupport_20261122_v1/orbit/forest_kinetic_bins/certified_native')
sys.path.insert(0,str(CN.parents[3]/'VariationalSharedFaceEvolution_20261120_v1'))
import branch
if not os.getenv('FACE_FIELD_RUNTIME'):
    rt=branch.js(branch.M/'material_finite_slack_20261107_v1/native_runtime_paths.json')
    os.execve(sys.executable,[sys.executable,'-B',__file__,*sys.argv[1:]],{**os.environ,**rt,'FACE_FIELD_RUNTIME':'1','OMP_NUM_THREADS':'2'})
import numpy as np,subprocess,tempfile
def read_state(cp):
    with tempfile.TemporaryDirectory(dir='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis') as td:
        f=Path(td)/'output';subprocess.run([branch.M/'material_kh_stop_20261106_v1/extract_ids',cp,f],check=True,stdout=subprocess.DEVNULL)
        z=np.fromfile(f,'<f8').reshape(-1,13)
    return np.ascontiguousarray(z[np.argsort(z[:,12])])
ref=branch.D/'common_gresho128_20261109_v1'
runs={'riemann':Path(branch.js(ref/'t06/result.json')['checkpoint'])}
for a in sys.argv[1:]:
    k,d=a.split('=',1);d=Path(d)
    cps=sorted(d.glob('khout.*.dat'),key=lambda p:p.stat().st_mtime)
    runs[k]=cps[-1]
def E(z):
    zz=z.astype(np.longdouble);return (zz[:,7]+.5*zz[:,6]*(zz[:,2]**2+zz[:,3]**2)).sum()
init=read_state(Path(sys.argv[1].split('=',1)[1])/'khout.000001.dat') if len(sys.argv)>1 else None
for k,cp in runs.items():
    z=read_state(cp);t=branch.stamp(cp)
    d=z[:,:2]-.5;r=np.linalg.norm(d,axis=1)
    unit=np.divide(d,r[:,None],out=np.zeros_like(d),where=r[:,None]>0)
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));target=ut[:,None]*np.c_[-unit[:,1],unit[:,0]]
    m=z[:,6];V=z[:,8];vel=z[:,2:4]
    out=dict(t=t,velocity_L1=float(np.sum(m*np.linalg.norm(vel-target,axis=1))/np.sum(m*ut)),
             density_volume_L1=float(np.sum(abs(m-V))/V.sum()),
             radial_velocity_RMS=float(np.sqrt(np.sum(m*np.sum(vel*unit,axis=1)**2)/m.sum())))
    if init is not None:out['dE/E']=float((E(z)-E(init))/E(init))
    log=cp.parent/'log'
    if log.is_file() and k!='riemann':
        rows=[dict(re.findall(r'(\w+)=(\S+)',l)) for l in log.read_text().splitlines() if l.startswith('[VAR_PRESSURE_ACCEPT] ')]
        if rows:
            s=sum(float(r['total_s']) for r in rows);out.update(steps=len(rows),us_per_gen_step=s*1e6/(len(z)*len(rows)))
    print('%-10s '%k+' '.join('%s=%.5g'%(a,b) for a,b in out.items()))
