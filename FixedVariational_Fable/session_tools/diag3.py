import sys,subprocess,json,glob,os,numpy as np
sys.path.insert(0,'/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
from sedov_exact import shock_radius
S=sys.argv[1];g=float(np.float32(5/3));R=shock_radius(.1,gamma=g,j=2)
X='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Research/MaterialVolume_20261105/material_kh_stop_20261106_v1/extract_ids'
F='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
for d in sorted(glob.glob(F+'sedov2d_*')):
    try:
        out=json.load(open(F+'local-'+os.path.basename(d)+'.out'))['output'] if os.path.exists(F+'local-'+os.path.basename(d)+'.out') else None
    except Exception:out=None
    if not out or not os.path.exists(out):print(os.path.basename(d),'no final');continue
    f=S+'/tmp_'+os.path.basename(d)+'.bin';subprocess.run([X,out,f],check=True,stdout=subprocess.DEVNULL)
    z=np.fromfile(f,'<f8').reshape(-1,13);m=z[:,6];U=z[:,7];V=z[:,8];rho=m/V;P=(g-1)*U/V;s=np.log(P/rho**g)
    r=np.hypot(z[:,0]-.5,z[:,1]-.5);q=(r>=.75*R)&(r<.96*R);ds=s[q]-np.polyval(np.polyfit(r[q],s[q],5),r[q])
    v=z[:,2:4];e=json.load(open(d+'/environment.json'))
    fl=' '.join(k.replace('GFS_VAR_AV_','')+'='+v2 for k,v2 in e.items() if 'VAR_AV' in k or 'HYDRO_MODE' in k or 'CENTER' in k)
    print('%-22s sd_s=%.3f sd_lnP=%.3f n>4=%4d  Ekin/E=%.4f | %s'%(os.path.basename(d),ds.std(),np.std(np.log(P[q])-np.polyval(np.polyfit(r[q],np.log(P[q]),5),r[q])),(rho>4).sum(),(.5*m*(v*v).sum(1)).sum()/(U.sum()+(.5*m*(v*v).sum(1)).sum()),fl))
