'''Over-dense cells (rho > 4, the strong-shock limit for gamma=5/3) against time in 2D Sedov runs.
Usage: sedov2d_overdense_time.py name=rundir ...'''
import os,sys,glob
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'sedov2d_compare.py')).read()
src=src.replace("os.execve(sys.executable,[sys.executable,'-B',__file__,","os.execve(sys.executable,[sys.executable,'-B',os.path.abspath(sys.argv[0]),")
src=src[:src.index("riemann=branch.D")]
exec(compile(src,'sedov2d_compare.py','exec'))
for a in sys.argv[1:]:
    k,d=a.split('=',1)
    for f in sorted(glob.glob(d+'/khout.*.dat')):
        z=read_state(Path(f));t=branch.stamp(Path(f))
        if t<=0:continue
        rho=z[:,6]/z[:,8];x=z[:,:2]-.5;r=np.hypot(x[:,0],x[:,1]);P=(5/3-1)*z[:,7]/z[:,8]
        Rs=np.sum(r*P*z[:,8])/np.sum(P*z[:,8])*1.2 if P.sum()>0 else 0     # rough radius from the pressure moment
        hot=rho>1.5;Rsh=np.percentile(r[hot],95) if hot.sum()>10 else 0
        shell=(r>0.85*Rsh)&(r<1.02*Rsh)
        print('%-10s t=%.4f  shock radius %.3f (%4.1f cells)  shell cells %5d  rho>4: %4d (%.1f %% of shell)  max rho %.2f'%(k,t,Rsh,Rsh*128,shell.sum(),(rho>4).sum(),100*(rho>4).sum()/max(shell.sum(),1),rho.max()))
