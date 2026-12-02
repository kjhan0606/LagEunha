import sys,glob,numpy as np
C='/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1'
sys.path.insert(0,C+'/Exam/Tests3D/KH3D');sys.path.insert(0,C+'/Exam/Tests3D/common')
import analyze,lag3d_io
W='/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/runs/'
runs={'riemann':(C+'/Research/VariationalSharedFaceEvolution_20261120_v1/native3d/kh_mcnally_matched/riemann/snap_*.l3d',0),
      'global':(W+'kh3d_cd16_C4_local/snap_*.l3d',0),'local4':(W+'kh3d_cd25_local4_t05/snap_*.l3d',0.5),'P8':(W+'kh3d_cd30_P8_t05/snap_*.l3d',0.5)}
out={}
for k,(p,off) in runs.items():
    for f in sorted(glob.glob(p)):
        d,m=lag3d_io.read_l3d(f);t=round(float(m['time'])+off,3)
        if 0.5<=t<=1.11:out.setdefault(t,{})[k]=float(analyze.mode_amplitude(d))
print('t      '+' '.join('%9s'%k for k in runs))
for t in sorted(out):print('%.3f  '%t+' '.join('%9.5f'%out[t][k] if k in out[t] else ' '*9 for k in runs))
