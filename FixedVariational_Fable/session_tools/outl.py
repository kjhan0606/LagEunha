import sys,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1';sys.path.insert(0,C+'/Exam/Tests3D/common');import lag3d_io
R=C+'/Research/Sedov3DRiemann_20261120_v1/output_validation/mean_trace/paper-cost-glass-475530/snap_000002.l3d'
F='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v6/snap_000002.l3d'
I='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/sedov3d_glass_fixw_v6/snap_000000.l3d'
def load(p):
    d,m=lag3d_io.read_l3d(p);o=np.argsort(d['id']);d={k:v[o] for k,v in d.items()};rho=d['mass']/d['vol'] if np.all(d['vol']>0) else lag3d_io.density(d)[o]
    return d,m,rho
dr,mr,rr=load(R);df,mf,rf=load(F);d0,m0,r0=load(I);g=mf['gamma']
Pf=(g-1)*rf*df['u'];Pr=(g-1)*rr*dr['u'];P0=(g-1)*r0*d0['u']
x0=np.c_[d0['x'],d0['y'],d0['z']];c=np.average(x0,axis=0,weights=d0['mass']*d0['u']);R0=np.linalg.norm(x0-c,axis=1)
xf=np.c_[df['x'],df['y'],df['z']];Rf=np.linalg.norm(xf-c,axis=1);xr=np.c_[dr['x'],dr['y'],dr['z']];Rr=np.linalg.norm(xr-c,axis=1)
hot=P0>1e-3;print('hot cells',hot.sum())
for name,P,rho,Rn in (('fixed',Pf,rf,Rf),('riemann',Pr,rr,Rr)):
    o=np.argsort(-P)[:6];print(name,'top pressure cells:');
    for i in o:print('   id %d P=%.1f rho=%.3f r_now=%.4f r0=%.4f initially_hot=%d  K=%.3g'%(df['id'][i],P[i],rho[i],Rn[i],R0[i],hot[i],P[i]/rho[i]**g))
for name,P,rho in (('fixed',Pf,rf),('riemann',Pr,rr)):
    print(name,'initially-hot cells: P median %.1f max %.1f rho median %.3f max %.3f'%(np.median(P[hot]),P[hot].max(),np.median(rho[hot]),rho[hot].max()))
o=np.argsort(-rf)[:5];print('fixed top density:',[(int(df['id'][i]),round(rf[i],2),round(Pf[i],1),round(Rf[i],4)) for i in o])
