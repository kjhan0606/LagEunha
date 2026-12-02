import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common')
import lag3d_io
d = sys.argv[1]; nu = float(sys.argv[2]); n = int(sys.argv[3]); k = 2*np.pi; kh = k/n; rate = 2*nu*k*k*(np.sin(kh)/kh)**2
print('expected KE decay rate %.6f (continuum %.6f)' % (rate, 2*nu*k*k)); ke0 = None
for f in sorted(glob.glob(d+'/snap_*.l3d')):
    q, m = lag3d_io.read_l3d(f); t = float(m['time']); ke = .5*np.sum(q['mass']*(q['vx']**2+q['vy']**2+q['vz']**2)); E = ke+np.sum(q['mass']*q['u'])
    amp = 2*np.sum(q['mass']*q['vx']*np.sin(2*np.pi*q['y']))/np.sum(q['mass'])
    if ke0 is None: ke0, E0 = ke, E
    print('t=%.3f  KE/KE0 %.6f  expected %.6f  ratio %.6f   amplitude/v0 %.6f   dE/E0 %.2e   rms vy,vz %.2e' % (t, ke/ke0, np.exp(-rate*t), ke/ke0/np.exp(-rate*t), amp/0.01, (E-E0)/E0, np.sqrt(np.mean(q['vy']**2+q['vz']**2))))
