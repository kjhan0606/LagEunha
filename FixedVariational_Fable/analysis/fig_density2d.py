'''Density maps of 2D snapshots side by side (cell-owner raster, periodic).
Usage: fig_density2d.py out.png "title" vmin vmax cmap name=khout_file ...'''
import os,sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("riemann=branch.D")]
exec(compile(src,'sedov2d_compare.py','exec'))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
out,title,vmin,vmax,cmap=sys.argv[1],sys.argv[2],float(sys.argv[3]),float(sys.argv[4]),sys.argv[5]
runs=[a.split('=',1) for a in sys.argv[6:]]
zs=[read_state(Path(p)) for _,p in runs]
Lx=float(np.ceil(zs[0][:,0].max()*4)/4);Ly=float(np.ceil(zs[0][:,1].max()*4)/4)
nx=384;ny=int(nx*Ly/Lx);X,Y=np.meshgrid((np.arange(nx)+.5)/nx*Lx,(np.arange(ny)+.5)/ny*Ly);pts=np.c_[X.ravel(),Y.ravel()]
fig,ax=plt.subplots(1,len(runs),figsize=(3.4*len(runs),3.4*Ly/Lx+.7));ax=np.atleast_1d(ax)
for a,(k,p),z in zip(ax,runs,zs):
    rho=z[:,6]/z[:,8];idx=raster(z,[Lx,Ly],False,pts)
    im=a.imshow(rho[idx].reshape(ny,nx),origin='lower',extent=[0,Lx,0,Ly],cmap=cmap,vmin=vmin,vmax=vmax)
    a.set_title('%s\nt=%.3f  rho [%.3f, %.3f]'%(k,branch.stamp(Path(p)),rho.min(),rho.max()),fontsize=9);a.set_xticks([]);a.set_yticks([])
fig.colorbar(im,ax=ax.tolist(),shrink=.85,label='density');fig.suptitle(title)
fig.savefig(out,dpi=110,bbox_inches='tight');print('saved',out)
