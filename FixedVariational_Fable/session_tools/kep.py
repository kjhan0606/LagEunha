import numpy as np,struct,json,sys
from pathlib import Path
R='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/KeplerRiemann20piRun_20261120_v1/'
plan=json.load(open(R+'plan.json'))
F={'id':(8,'<u8'),'x':(24,'<f8'),'y':(32,'<f8'),'m':(48,'<f8'),'vx':(56,'<f8'),'vy':(64,'<f8'),'W':(576,'<f8'),'U':(672,'<f8'),'V':(688,'<f8')}
def read(p):
    d=Path(p).read_bytes();h=struct.unpack('<iIQIIQQQIIQ',d[:64]);assert h[3]==696 and len(d)==64+h[2]*696+52
    t=struct.unpack('<d',d[-52:-44])[0]
    a={k:np.ndarray((h[2],),dtype=ty,buffer=d,offset=64+o,strides=(696,)).copy() for k,(o,ty) in F.items()}
    i=np.argsort(a['id']);return t,{k:v[i] for k,v in a.items()}
g=5/3
t0,a0=read(plan['initial_reference']);t,a=read(R+'segment_00009_t1.25/khout.056632.dat')
r0=np.hypot(a0['x']-3,a0['y']-3);r=np.hypot(a['x']-3,a['y']-3)
P0=(g-1)*a0['U']/a0['V'];P=(g-1)*a['U']/a['V'];rho0=a0['m']/a0['V'];rho=a['m']/a['V']
K0=P0/rho0**g;K=P/rho**g
print('t',t0,t,'N',len(r),'P0 range',P0.min(),P0.max(),'rho0 range',rho0.min(),rho0.max())
eps=.01175
vc=lambda r:r/(r*r+eps*eps)**.75
bins=[0,.003,.006,.012,.025,.05,.1,.2,.35,.5,.7,1,1.4,1.8,2,2.2,2.5,3.2]
print('%-13s %6s %9s %9s %9s %9s %9s %9s %8s %8s'%('r0 bin','n','rho0','h=sqrtV','P/P0 med','P/P0 max','K/K0 med','rho/rho0','Mach0','Mach'))
for lo,hi in zip(bins[:-1],bins[1:]):
    s=(r0>=lo)&(r0<hi)
    if s.sum()==0:continue
    cs0=np.sqrt(g*P0[s]/rho0[s]);cs=np.sqrt(g*P[s]/rho[s]);v=np.hypot(a['vx'][s],a['vy'][s])
    print('%5.3f-%5.3f %6d %9.3g %9.3g %9.4g %9.4g %9.4g %9.4g %8.3g %8.3g'%(lo,hi,s.sum(),np.median(rho0[s]),np.median(np.sqrt(a['V'][s])),np.median(P[s]/P0[s]),np.max(P[s]/P0[s]),np.median(K[s]/K0[s]),np.median(rho[s]/rho0[s]),np.median(v/cs0),np.median(v/cs)))
# thermal energy bookkeeping
dU=a['U']-a0['U'];KE=.5*a['m']*(a['vx']**2+a['vy']**2);KE0=.5*a0['m']*(a0['vx']**2+a0['vy']**2)
for name,s in [('core r0<.05',r0<.05),('r0 .05-.5',(r0>=.05)&(r0<.5)),('disk .5-2',(r0>=.5)&(r0<2)),('outer',r0>=2)]:
    print(name,'n',s.sum(),'mass',a['m'][s].sum(),'U0',a0['U'][s].sum(),'U',a['U'][s].sum(),'dU',dU[s].sum(),'KE0',KE0[s].sum(),'KE',KE[s].sum(),'dU/KE0',dU[s].sum()/KE0[s].sum())
i=np.where(a['id']==138877)[0]
if len(i):
    i=i[0];d=np.hypot(a['x']-a['x'][i],a['y']-a['y'][i]);o=np.argsort(d)[:8]
    print('cell 138877: r0',r0[i],'r',r[i],'V',a['V'][i],'V0',a0['V'][i],'W',a['W'][i],'P/P0',P[i]/P0[i],'rho',rho[i],'v',np.hypot(a['vx'][i],a['vy'][i]),'vc',vc(r[i]))
    for j in o:print('   nb id',a['id'][j],'dist',d[j],'r',r[j],'sqrtV',np.sqrt(a['V'][j]),'W',a['W'][j],'P/P0',P[j]/P0[j],'rho',rho[j])
# nearest neighbor distance ratio in core
from scipy.spatial import cKDTree
tr=cKDTree(np.c_[a['x'],a['y']]);dd,_=tr.query(np.c_[a['x'],a['y']],k=2);q=dd[:,1]/np.sqrt(a['V'])
for name,s in [('core',r0<.05),('disk',(r0>=.5)&(r0<2))]:
    print(name,'nn dist / sqrtV: min %.3g  1%% %.3g  median %.3g'%(q[s].min(),np.percentile(q[s],1),np.median(q[s])),' min abs dist %.3g'%dd[s,1].min(), ' W/d2 max %.3g'%np.max(np.abs(a['W'][s])/dd[s,1]**2))
