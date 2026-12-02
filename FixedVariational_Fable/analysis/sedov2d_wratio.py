'''|W_i-W_nn|/d^2 of each cell with its nearest neighbour versus radius (2D Sedov final snapshots).'''
import os,sys,glob
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
exec(compile(src[:src.index("riemann=branch.D")],'x','exec'))
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
from sedov_exact import shock_radius
R=shock_radius(.1,gamma=float(np.float32(5/3)),j=2)
for a in sys.argv[1:]:
    k,d=a.split('=',1);cp=sorted(glob.glob(d+'/khout.*.dat'),key=os.path.getmtime)[-1]
    z=read_state(Path(cp));x=z[:,:2]%1.0;r=np.linalg.norm(z[:,:2]-.5,axis=1)/R
    dd,j=cKDTree(x,boxsize=1.0).query(x,k=2);j=j[:,1];pr=np.abs(z[:,9]-z[j,9])/dd[:,1]**2;dm=dd[:,1]/np.sqrt(z[:,8])
    out=[]
    for lo,hi in ((0,.5),(.5,.9),(.9,1.0),(1.0,1.1),(1.1,1.5),(1.5,9)):
        s=(r>=lo)&(r<hi);out.append('r/R[%.1f,%.1f) n=%d pr max %.2f p99 %.2f n(pr>1)=%d dmin/h min %.2f'%(lo,hi,s.sum(),pr[s].max(),np.percentile(pr[s],99),(pr[s]>1).sum(),dm[s].min()))
    print(k);print('   '+'\n   '.join(out))
