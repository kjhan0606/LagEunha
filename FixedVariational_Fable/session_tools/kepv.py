import numpy as np,struct
from pathlib import Path
B='/gpfs/kjhan/LagForce/Kepler_Q1_BoundedGlobal_20261029/'
F={'id':(8,'<u8'),'x':(24,'<f8'),'y':(32,'<f8'),'m':(48,'<f8'),'vx':(56,'<f8'),'vy':(64,'<f8'),'W':(576,'<f8'),'U':(672,'<f8'),'V':(688,'<f8')}
def read(p):
    d=Path(p).read_bytes();h=struct.unpack('<iIQIIQQQIIQ',d[:64]);print(p.split('/')[-1],'hdr',h[:5],'len',len(d),'tail',len(d)-64-h[2]*696)
    assert h[3]==696
    t=struct.unpack('<d',d[64+h[2]*696:64+h[2]*696+8])[0] if len(d)-64-h[2]*696>=8 else np.nan
    a={k:np.ndarray((h[2],),dtype=ty,buffer=d,offset=64+o,strides=(696,)).copy() for k,(o,ty) in F.items()}
    i=np.argsort(a['id']);return t,{k:v[i] for k,v in a.items()}
g=5/3
t0,a0=read(B+'native_u64_w0_initial_20261101_v1/initial696.bin')
t,a=read(B+'native_u64_kdk_individual_20261104_v1/kdk_block2_wallkdk_v1/run_wall_lts_kdk_t4030_to20pi_v2/khout.227344.dat')
print('t0',t0,'t',t,'ids equal',np.array_equal(a0['id'],a['id']),'m equal',np.array_equal(a0['m'],a['m']))
for nm,b in (('init',a0),('final',a)):
    print(nm,'x',b['x'].min(),b['x'].max(),'U',b['U'].min(),b['U'].max(),'V',b['V'].min(),b['V'].max(),'W',b['W'].min(),b['W'].max())
cx=cy=3.0
r0=np.hypot(a0['x']-cx,a0['y']-cy);r=np.hypot(a['x']-cx,a['y']-cy)
P0=(g-1)*a0['U']/a0['V'];P=(g-1)*a['U']/a['V'];rho0=a0['m']/a0['V'];rho=a['m']/a['V'];K0=P0/rho0**g;K=P/rho**g
v0=np.hypot(a0['vx'],a0['vy']);print('initial speed at r0~1:',np.median(v0[(r0>.98)&(r0<1.02)]),' at r0<.02 max',v0[r0<.02].max() if (r0<.02).any() else None,' rmin',r0.min())
bins=[0,.003,.006,.012,.025,.05,.1,.2,.35,.5,.7,1,1.4,1.8,2,2.2,2.5,3.2]
print('%-13s %6s %9s %9s %9s %9s %9s %9s %8s'%('r0 bin','n','rho0','h=sqrtV','P/P0 med','P/P0 max','K/K0 med','rho/rho0','Mach'))
for lo,hi in zip(bins[:-1],bins[1:]):
    s=(r0>=lo)&(r0<hi)
    if s.sum()==0:continue
    cs=np.sqrt(g*P[s]/rho[s]);v=np.hypot(a['vx'][s],a['vy'][s])
    print('%5.3f-%5.3f %6d %9.3g %9.3g %9.4g %9.4g %9.6g %9.4g %8.3g'%(lo,hi,s.sum(),np.median(rho0[s]),np.median(np.sqrt(a['V'][s])),np.median(P[s]/P0[s]),np.max(P[s]/P0[s]),np.median(K[s]/K0[s]),np.median(rho[s]/rho0[s]),np.median(v/cs)))
from scipy.spatial import cKDTree
tr=cKDTree(np.c_[a['x'],a['y']]);dd,_=tr.query(np.c_[a['x'],a['y']],k=2);q=dd[:,1]/np.sqrt(a['V'])
for name,s in [('r0<.5',r0<.5),('disk',(r0>=.5)&(r0<2))]:
    print(name,'nn dist/sqrtV: min %.3g 1%% %.3g median %.3g'%(q[s].min(),np.percentile(q[s],1),np.median(q[s])))
