import sys,glob,json,numpy as np
from pathlib import Path
R='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalRT_20261118_v1'
sys.path.insert(0,R);import riemann_density_comparison as K
ri=K.paper_riemann_outputs();pv=K.indices['PV'];rt=np.array(sorted(ri));pt=np.array(sorted(pv))
nx=256;xs=(np.arange(nx)+.5)*K.box_width/nx;ys=(np.arange(2*nx)+.5)/(2*nx);grid=np.stack(np.meshgrid(xs,ys),axis=-1).reshape(-1,2)
mine={}
for d in sys.argv[1:]:
    for t,f in K.outputs(sorted(Path(p) for p in glob.glob(d+'/rtout.*.dat'))).items():mine.setdefault(round(t,4),f)
print('t      final vs Riemann   archived variational vs Riemann   rho range final')
for t in sorted(mine):
    if t<=0:continue
    k=rt[np.argmin(abs(rt-t))]
    if abs(k-t)>2e-4:continue
    ref=K.density(K.state(ri[k]),grid);s=K.state(mine[t]);f=K.density(s,grid)
    a=pt[np.argmin(abs(pt-t))];arch=abs(K.density(K.state(pv[a]),grid)-ref).sum()/ref.sum() if abs(a-t)<2e-4 else float('nan')
    rho=s[:,6]/s[:,8];print('%.3f   %.4f %%           %.4f %%                       [%.3f, %.3f]'%(t,100*abs(f-ref).sum()/ref.sum(),100*arch,rho.min(),rho.max()))
