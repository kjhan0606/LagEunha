'''Geometric volume rate of the cells (GFS_VAR_FORCE_DUMP, build2d/v26+: ledger 10 = kinematic part at fixed weights,
11 = weight part). Exact Gresho flow is incompressible: Vdot/V should vanish.'''
import sys,numpy as np
from scipy.spatial import cKDTree
for path in sys.argv[1:]:
    a=np.fromfile(path);n=int(a[0]);a=a[1:].reshape(n,19);x=a[:,:2];m=a[:,4];V=a[:,5];P=a[:,6];L=a[:,7:]
    r=np.linalg.norm(x-.5,axis=1);zone=(r>.2)&(r<.375)
    dd,j=cKDTree(x%1,boxsize=1.0).query(x%1,k=2);j=j[:,1];dm=dd[:,1]/np.sqrt(V)
    bv=L[:,10]/V;vd=L[:,11]/V;tot=bv+vd;anti=.5*(tot-tot[j]);sym=.5*(tot+tot[j])
    print(path.split('/')[-1])
    for nm,s in (('core r<.15',r<.15),('zone',zone),('dmin>.6h',zone&(dm>.6)),('dmin .4-.6',zone&(dm>.4)&(dm<=.6)),('dmin<.4h',zone&(dm<.4))):
        print('  %-11s n=%5d  rms Vdot/V: kinematic %.3f  weights %.3f  total %.4f (median |.| %.4f) ; nearest pair antisym %.4f sym %.4f ; rms(P_i-P_j)/P %.2e ; rms(rho-1) %.2e'%(nm,s.sum(),np.sqrt((bv[s]**2).mean()),np.sqrt((vd[s]**2).mean()),np.sqrt((tot[s]**2).mean()),np.median(np.abs(tot[s])),np.sqrt((anti[s]**2).mean()),np.sqrt((sym[s]**2).mean()),np.sqrt((((P-P[j])/P)[s]**2).mean()),np.sqrt((((m/V)-1)[s]**2).mean())))
