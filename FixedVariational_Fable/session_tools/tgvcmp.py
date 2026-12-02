import sys, glob, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1/Exam/Tests3D/common'); import lag3d_io
def load(d):
    f = sorted(glob.glob(d+'/snap_*.l3d'))[-1]; q, m = lag3d_io.read_l3d(f); o = np.argsort(q['id']); return {k: v[o] for k, v in q.items()}, float(m['time'])
a, ta = load(sys.argv[1]); M = a['mass'].sum(); ke = lambda q: .5*np.sum(q['mass']*(q['vx']**2+q['vy']**2+q['vz']**2))/M
print('%s t=%.4f KE/M %.8f  thermal/M %.8f' % (sys.argv[1], ta, ke(a), np.sum(a['mass']*a['u'])/M))
for d in sys.argv[2:]:
    b, tb = load(d); dv = np.sqrt((a['vx']-b['vx'])**2+(a['vy']-b['vy'])**2+(a['vz']-b['vz'])**2); L = 2*np.pi
    dx = np.sqrt(sum(((a[k]-b[k]+L/2) % L-L/2)**2 for k in 'xyz'))
    print('%s t=%.4f KE/M %.8f  thermal/M %.8f   vs first: rms dv %.2e  max dv %.2e  rms dx/h %.2e  max dx/h %.2e  rel rms du %.2e' % (d, tb, ke(b), np.sum(b['mass']*b['u'])/M, np.sqrt(np.mean(dv**2)), dv.max(), np.sqrt(np.mean(dx**2))/(L/64), dx.max()/(L/64), np.sqrt(np.mean((a['u']/b['u']-1)**2))))
