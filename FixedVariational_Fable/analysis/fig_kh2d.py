import os,sys,glob
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("riemann=branch.D")]
exec(compile(src,'sedov2d_compare.py','exec'))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
d=sys.argv[1];files=sorted(glob.glob(d+'/khout.*.dat'),key=os.path.getmtime)
want=[.25,.5,.75,1.0,1.25,1.5,1.75,2.0];sel=[]
for t in want:
    c=[f for f in files if abs(branch.stamp(Path(f))-t)<2e-3]
    if c:sel.append((t,c[0]))
z0=read_state(Path(files[0]));Lx=float(np.ceil(z0[:,0].max()*4)/4);Ly=float(np.ceil(z0[:,1].max()*4)/4)
nx=256;ny=int(nx*Ly/Lx);X,Y=np.meshgrid((np.arange(nx)+.5)/nx*Lx,(np.arange(ny)+.5)/ny*Ly);pts=np.c_[X.ravel(),Y.ravel()]
fig,ax=plt.subplots(1,len(sel),figsize=(2.6*len(sel),2.6*Ly/Lx+.6))
ax=np.atleast_1d(ax)
for a,(t,f) in zip(ax,sel):
    z=read_state(Path(f));rho=z[:,6]/z[:,8];idx=raster(z,[Lx,Ly],False,pts)
    im=a.imshow(rho[idx].reshape(ny,nx),origin='lower',extent=[0,Lx,0,Ly],cmap='viridis',vmin=.9,vmax=2.1);a.set_title('t=%.2f'%t);a.set_xticks([]);a.set_yticks([])
fig.colorbar(im,ax=ax.tolist(),shrink=.8,label='density')
fig.suptitle('2D KH 128x256, dynamic variational (NABS law)')
fig.savefig(sys.argv[2],dpi=110,bbox_inches='tight');print('saved',[t for t,_ in sel],Lx,Ly)
