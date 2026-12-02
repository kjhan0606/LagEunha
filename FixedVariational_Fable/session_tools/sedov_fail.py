import sys,subprocess,numpy as np
X='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_kh_stop_20261106_v1/extract_ids'
def rd(p,f):
    subprocess.run([X,p,f],check=True,stdout=subprocess.DEVNULL);return np.fromfile(f,'<f8').reshape(-1,13)
g=5/3
for p in sys.argv[2:]:
    z=rd(p,sys.argv[1]+'/t.bin');m=z[:,6];U=z[:,7];V=z[:,8];x=z[:,:2]-.5;r=np.hypot(x[:,0],x[:,1]);v=z[:,2:4]
    e=x/np.maximum(r[:,None],1e-30);vr=(v*e).sum(1);P=(g-1)*U/V
    o=np.argsort(U)[:6];h=np.sqrt(V.mean())
    print(p.split('/')[-2],p.split('/')[-1],'N',len(z),'h',h,'Etot',(U+.5*m*(v*v).sum(1)).sum())
    print(' lowest U cells: r/h, U, P, V/Vmean, vr, ids',[(round(r[i]/h,2),float('%.3g'%U[i]),float('%.3g'%P[i]),round(V[i]/V.mean(),3),float('%.3g'%vr[i]),int(z[i,4])) for i in o])
    o2=np.argsort(r)[:25]
    print(' innermost cells: r/h, P, V/Vmean, vr, KE/U')
    for i in o2:print('   %.2f  P=%.4g  V=%.3f  vr=%.4g  KE/U=%.3g  W=%.4g'%(r[i]/h,P[i],V[i]/V.mean(),vr[i],.5*m[i]*(v[i]**2).sum()/U[i],z[i,5]))
