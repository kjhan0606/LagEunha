'''Force components of a GFS_VAR_FORCE_DUMP file in the Gresho shear zone (build2d/v25+: contact force in ledger 8,9):
acceleration noise of pressure, AV, weight reaction, contact; robust statistics.'''
import sys,numpy as np
from scipy.spatial import cKDTree
def st(p,s):
    a=np.sqrt((p[s]**2).sum(1));q=np.sort(a**2)[::-1]
    return 'rms %6.3f med %6.3f p90 %6.3f p99 %6.2f top1%%share %.2f'%(np.sqrt((a**2).mean()),np.median(a),np.percentile(a,90),np.percentile(a,99),q[:max(1,len(q)//100)].sum()/max(q.sum(),1e-300))
for path in sys.argv[1:]:
    a=np.fromfile(path);n=int(a[0]);a=a[1:].reshape(n,19);x=a[:,:2];v=a[:,2:4];m=a[:,4];V=a[:,5];L=a[:,7:]
    d=x-.5;r=np.linalg.norm(d,axis=1);u=d/r[:,None]
    ut=np.where(r<.2,5*r,np.where(r<.4,2-5*r,0));aex=-(ut**2/r)[:,None]*u
    parts={'pressure':(L[:,4:6]-L[:,2:4]-L[:,0:2])/m[:,None]-aex,'AV':L[:,2:4]/m[:,None],'weights':(L[:,6:8]-L[:,4:6]-L[:,8:10])/m[:,None],'contact':L[:,8:10]/m[:,None],
           'press+weights':(L[:,6:8]-L[:,2:4]-L[:,0:2]-L[:,8:10])/m[:,None]-aex,'total':L[:,6:8]/m[:,None]-aex}
    dd,j=cKDTree(x%1,boxsize=1.0).query(x%1,k=2);dm=dd[:,1]/np.sqrt(V);hasc=(np.abs(L[:,8:10]).sum(1)>0)
    print(path.split('/')[-1],' cells with contact force:',int(hasc.sum()))
    for zn,s in (('shear .2-.375',(r>.2)&(r<.375)),('  no-contact cells',(r>.2)&(r<.375)&~hasc),('  dmin<.4h',(r>.2)&(r<.375)&(dm<.4)),('  dmin<.4h no-contact',(r>.2)&(r<.375)&(dm<.4)&~hasc),('  dmin>.6h',(r>.2)&(r<.375)&(dm>.6))):
        print('  %-22s n=%5d'%(zn,s.sum()))
        for k,p in parts.items():print('      %-14s %s'%(k,st(p,s)))
