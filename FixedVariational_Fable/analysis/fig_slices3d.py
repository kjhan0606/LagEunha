'''Mid-plane density slices (nearest generator) of 3D .l3d snapshots.
Usage: fig_slices3d.py out.png "title" zoom vmin vmax log name=path ...   (zoom: half-width around box centre, 0 = full box)'''
import sys,numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common');import lag3d_io
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
out,title,zoom,vmin,vmax,lg=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),float(sys.argv[5]),sys.argv[6]=='1'
runs=[a.split('=',1) for a in sys.argv[7:]]
fig,ax=plt.subplots(1,len(runs),figsize=(3.3*len(runs),3.6));ax=np.atleast_1d(ax)
for a,(k,p) in zip(ax,runs):
    d,m=lag3d_io.read_l3d(p);rho=lag3d_io.density(d);b=m['box'];L=np.array([b[1]-b[0],b[3]-b[2],b[5]-b[4]])
    x=np.c_[d['x']-b[0],d['y']-b[2],d['z']-b[4]]%L;c=L/2
    hx=zoom if zoom>0 else L[0]/2;hy=zoom if zoom>0 else L[1]/2;n=384
    X,Y=np.meshgrid(np.linspace(c[0]-hx,c[0]+hx,n),np.linspace(c[1]-hy,c[1]+hy,int(n*hy/hx)))
    q=np.c_[X.ravel()%L[0],Y.ravel()%L[1],np.full(X.size,c[2])]
    _,i=cKDTree(x,boxsize=L).query(q);img=rho[i].reshape(X.shape)
    im=a.imshow(np.log10(img) if lg else img,origin='lower',extent=[-hx,hx,-hy,hy],cmap='inferno',vmin=vmin,vmax=vmax)
    a.set_title('%s  t=%.3g'%(k,m['time']),fontsize=9);a.set_xticks([]);a.set_yticks([])
fig.colorbar(im,ax=ax.tolist(),shrink=.85,label='log10 density' if lg else 'density');fig.suptitle(title)
fig.savefig(out,dpi=110,bbox_inches='tight');print('saved',out)
