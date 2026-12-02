import sys,subprocess,os,tempfile,numpy as np
X='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_kh_stop_20261106_v1/extract_ids'
def rd(p,f):
    f=tempfile.mktemp(dir=os.path.dirname(f),suffix='.bin');subprocess.run([X,p,f],check=True,stdout=subprocess.DEVNULL);z=np.fromfile(f,'<f8').reshape(-1,13);os.remove(f);return z
g=5/3
for p in sys.argv[2:]:
    z=rd(p,sys.argv[1]+'/t.bin');m=z[:,6];U=z[:,7];V=z[:,8];x=z[:,:2]-.5;r=np.hypot(x[:,0],x[:,1]);v=z[:,2:4]
    e=x/np.maximum(r[:,None],1e-30);vr=(v*e).sum(1);P=(g-1)*U/V;h=np.sqrt(V.mean())
    print(p.split('/')[-2],'cols sample',z[0])
    # radial profile of P (median, min, max) in bins of 0.5h
    for lo in np.arange(0,10,0.5):
        q=(r>=lo*h)&(r<(lo+.5)*h)
        if q.sum():print('  r/h %.1f-%.1f n=%d  P med %.3g min %.3g max %.3g  vr med %.3g  V/V0 %.3f'%(lo,lo+.5,q.sum(),np.median(P[q]),P[q].min(),P[q].max(),np.median(vr[q]),np.median(V[q])/V.mean()))
    i=np.argmin(U);d=np.hypot(x[:,0]-x[i,0],x[:,1]-x[i,1]);o=np.argsort(d)[:9]
    print(' failing cell r/h %.2f U %.3g; neighbours: dist/h, dr/h (radial offset), P, vr, vt, V/V0'%(r[i]/h,U[i]))
    for k in o:
        vt=v[k,0]*(-e[k,1])+v[k,1]*e[k,0]
        print('   %.2f  %+.2f  P=%.3g  vr=%+.3g vt=%+.3g  V=%.3f U=%.3g'%(d[k]/h,(r[k]-r[i])/h,P[k],vr[k],vt,V[k]/V.mean(),U[k]))
