from rd import *
import pickle
np.set_printoptions(linewidth=250,precision=4,suppress=True)
RD=RIEM.parent.parent
def run(name,files):
  print('==',name)
  for cp in files:
    t=branch.stamp(cp)
    if t<0.25:continue
    G=pickle.load(open('%s_geo_%.2f.pkl'%(name,t),'rb'))
    z=read_state(cp);d=z[:,:2]-.5;r=np.linalg.norm(d,axis=1)
    rho=z[:,6]/z[:,8];g=1.4;P=(g-1)*z[:,7]/z[:,8]
    zone=(r>.2)&(r<.375);pr=G['pr'];out=[]
    for a,b in ((0,.5),(.5,.9),(.9,.99),(.99,99)):
        s=zone&(pr>=a)&(pr<b)
        out.append('pr[%.2f,%.2f) n=%d rms(rho-1)=%.2e'%(a,b,s.sum(),np.sqrt(np.mean((rho[s]-1)**2)) if s.any() else 0))
    print('t=%.2f zone rms(rho-1)=%.2e | '%(t,np.sqrt(np.mean((rho[zone]-1)**2)))+' | '.join(out))
run('strain',snaps(V+'gresho2d_v8_strain'))
run('riemann',sorted(set(snaps(RD/'t03')[1:]+snaps(RD/'t06')[1:]),key=lambda p:branch.stamp(p)))
