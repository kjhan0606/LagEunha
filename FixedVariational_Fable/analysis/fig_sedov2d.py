import os,sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("json.dump(out")]
exec(compile(src,'sedov2d_compare.py','exec'))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
names=[k for k in maps if k!='dynamic_orig']
fig,ax=plt.subplots(2,len(names),figsize=(4*len(names),8.2),gridspec_kw=dict(height_ratios=[1,.62]))
c=rr[:-1]+.5*np.diff(rr)
for i,k in enumerate(names):
    a=ax[0,i];im=a.imshow(maps[k][0].reshape(side,side),origin='lower',extent=[0,1,0,1],cmap='inferno',vmin=0,vmax=4.5)
    a.set_xlim(.5-1.25*R,.5+1.25*R);a.set_ylim(.5-1.25*R,.5+1.25*R);a.set_title(k);a.set_xticks([]);a.set_yticks([])
    b=ax[1,i];b.plot(c/R,th[0],'k-',lw=1,label='Sedov theory');b.plot(c/R,rings(maps[k][0]),'C3',lw=1.2,label=k)
    if k!='riemann':b.plot(c/R,rings(maps['riemann'][0]),'C0--',lw=.8,label='riemann')
    b.set_xlim(.6,1.25);b.set_ylim(0,4.2);b.set_xlabel('r/R');b.legend(fontsize=7,loc='upper left')
fig.colorbar(im,ax=ax[0,:].tolist(),shrink=.8,label='density')
fig.suptitle('2D Sedov 128$^2$ glass, t=0.1: density',y=.99)
out=os.environ.get('FIG_OUT','/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/figs/sedov2d_density.png')
fig.savefig(out,dpi=110,bbox_inches='tight');print('saved',out)
