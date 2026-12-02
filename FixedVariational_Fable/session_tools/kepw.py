import numpy as np,struct,json,glob,os
from pathlib import Path
from scipy.spatial import Delaunay
R='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/KeplerRiemann20piRun_20261120_v1/'
plan=json.load(open(R+'plan.json'))
F={'id':(8,'<u8'),'x':(24,'<f8'),'y':(32,'<f8'),'m':(48,'<f8'),'W':(576,'<f8'),'U':(672,'<f8'),'V':(688,'<f8')}
def read(p):
    d=Path(p).read_bytes();h=struct.unpack('<iIQIIQQQIIQ',d[:64]);t=struct.unpack('<d',d[-52:-44])[0]
    a={k:np.ndarray((h[2],),dtype=ty,buffer=d,offset=64+o,strides=(696,)).copy() for k,(o,ty) in F.items()}
    i=np.argsort(a['id']);return t,{k:v[i] for k,v in a.items()}
t0,a0=read(plan['initial_reference']);r0=np.hypot(a0['x']-3,a0['y']-3)
files=[plan['initial_reference'],plan['restart']]+[json.load(open(f))['snapshot'] for f in sorted(glob.glob(R+'segment_*/result.json'))]
zones=[('.5-.7',(.5,.7)),('.7-1',(.7,1)),('1-1.4',(1,1.4)),('1.4-2',(1.4,2)),('.1-.5',(.1,.5))]
print('pairs = Delaunay edges with both ends in the zone (by initial radius); q=|Wi-Wj|/d^2')
print('%9s '%'t'+' '.join('%22s'%('%s rms / 99.9%% / max'%n) for n,_ in zones))
seen=set()
for f in files:
    if f in seen or not os.path.exists(f):continue
    seen.add(f);t,a=read(f);P=np.c_[a['x'],a['y']];tri=Delaunay(P).simplices
    e=np.vstack([tri[:,[0,1]],tri[:,[1,2]],tri[:,[2,0]]]);e=np.unique(np.sort(e,1),axis=0)
    d2=((P[e[:,0]]-P[e[:,1]])**2).sum(1);q=np.abs(a['W'][e[:,0]]-a['W'][e[:,1]])/d2
    out=[]
    for n,(lo,hi) in zones:
        s=(r0[e[:,0]]>=lo)&(r0[e[:,0]]<hi)&(r0[e[:,1]]>=lo)&(r0[e[:,1]]<hi)
        out.append('%7.4f/%7.4f/%7.3f'%(np.sqrt(np.mean(q[s]**2)),np.percentile(q[s],99.9),q[s].max()))
    print('%9.6f '%t+' '.join('%22s'%o for o in out))
