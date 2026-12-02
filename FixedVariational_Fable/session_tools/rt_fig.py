import sys,glob,numpy as np
from pathlib import Path
R='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/OriginalPVVariationalRT_20261118_v1'
sys.path.insert(0,R);import riemann_density_comparison as K
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
ri=K.paper_riemann_outputs();rt=np.array(sorted(ri));mine={}
for d in sys.argv[2:]:
    for t,f in K.outputs(sorted(Path(p) for p in glob.glob(d+'/rtout.*.dat'))).items():mine.setdefault(round(t,4),f)
nx=256;xs=(np.arange(nx)+.5)*K.box_width/nx;ys=(np.arange(2*nx)+.5)/(2*nx);grid=np.stack(np.meshgrid(xs,ys),axis=-1).reshape(-1,2)
times=[0.6,1.2];fig,ax=plt.subplots(1,2*len(times),figsize=(2.6*2*len(times)+1,5.6))
for c,t in enumerate(times):
    k=rt[np.argmin(abs(rt-t))];a=K.density(K.state(ri[k]),grid).reshape(2*nx,nx);b=K.density(K.state(mine[min(mine,key=lambda u:abs(u-t))]),grid).reshape(2*nx,nx)
    for q,(name,img) in enumerate((('Riemann',a),('final candidate',b))):
        im=ax[2*c+q].imshow(img,origin='lower',extent=[0,K.box_width,0,1],cmap='viridis',vmin=.95,vmax=2.05);ax[2*c+q].set_title('%s\nt=%.1f'%(name,t),fontsize=9);ax[2*c+q].set_xticks([]);ax[2*c+q].set_yticks([])
fig.colorbar(im,ax=ax.tolist(),shrink=.8,label='density');fig.suptitle('2D RT 128x256 (gravity, reflecting top/bottom walls): density')
fig.savefig(sys.argv[1],dpi=110,bbox_inches='tight');print('saved',sys.argv[1])
