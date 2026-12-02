import numpy as np,struct,json,glob,os
from pathlib import Path
from scipy.spatial import cKDTree
R='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/KeplerRiemann20piRun_20261120_v1/'
plan=json.load(open(R+'plan.json'))
F={'id':(8,'<u8'),'x':(24,'<f8'),'y':(32,'<f8'),'m':(48,'<f8'),'vx':(56,'<f8'),'vy':(64,'<f8'),'W':(576,'<f8'),'U':(672,'<f8'),'V':(688,'<f8')}
def read(p):
    d=Path(p).read_bytes();h=struct.unpack('<iIQIIQQQIIQ',d[:64]);assert h[3]==696 and len(d)==64+h[2]*696+52
    t=struct.unpack('<d',d[-52:-44])[0]
    a={k:np.ndarray((h[2],),dtype=ty,buffer=d,offset=64+o,strides=(696,)).copy() for k,(o,ty) in F.items()}
    i=np.argsort(a['id']);return t,{k:v[i] for k,v in a.items()}
g=5/3
t0,a0=read(plan['initial_reference']);r0=np.hypot(a0['x']-3,a0['y']-3)
K0=(g-1)*a0['U']/a0['V']/(a0['m']/a0['V'])**g
files=[plan['restart']]+[json.load(open(f))['snapshot'] for f in sorted(glob.glob(R+'segment_*/result.json'))]
sel=[('core<.05',r0<.05),('.5-.7',(r0>=.5)&(r0<.7)),('.7-1',(r0>=.7)&(r0<1)),('1-1.4',(r0>=1)&(r0<1.4)),('1.4-2',(r0>=1.4)&(r0<2))]
KE0=.5*a0['m']*(a0['vx']**2+a0['vy']**2);L0=a0['m']*((a0['x']-3)*a0['vy']-(a0['y']-3)*a0['vx'])
print('%9s | %s | core dU/KE0  core dL/L0  core <r>/<r0> | core nn/sqrtV min, 1%%, #pairs<0.1'%('t',' '.join('%10s'%n for n,_ in sel)))
seen=set()
for f in files:
    if f in seen or not os.path.exists(f):continue
    seen.add(f);t,a=read(f)
    K=(g-1)*a['U']/a['V']/(a['m']/a['V'])**g
    c=sel[0][1];r=np.hypot(a['x']-3,a['y']-3);L=a['m']*((a['x']-3)*a['vy']-(a['y']-3)*a['vx'])
    tr=cKDTree(np.c_[a['x'],a['y']]);dd,_=tr.query(np.c_[a['x'][c],a['y'][c]],k=2);q=dd[:,1]/np.sqrt(a['V'][c])
    print('%9.6f | %s | %10.4g %10.3g %10.4g | %9.3g %8.3g %5d'%(t,' '.join('%10.5g'%(np.median(K[s]/K0[s])-1) for _,s in sel),(a['U'][c]-a0['U'][c]).sum()/KE0[c].sum(),(L[c].sum()-L0[c].sum())/L0[c].sum(),np.average(r[c],weights=a['m'][c])/np.average(r0[c],weights=a['m'][c]),q.min(),np.percentile(q,1),(q<.1).sum()))
