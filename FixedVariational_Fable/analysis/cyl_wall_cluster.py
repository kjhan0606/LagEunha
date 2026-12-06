# The wall generators at the front of the cylinder: positions, weights, velocities, and the cells they own (power diagram
# rasterised near the cluster).  python3 cyl_wall_cluster.py <snapshot> <out.png> [half-width]
import sys, numpy as np
sys.path.insert(0, '/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1/analysis')
import kepler_score as ks
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C = np.array([2.5, 2.0]); Rc = 0.5
S = ks.state(sys.argv[1]); hw = float(sys.argv[3]) if len(sys.argv) > 3 else 0.06
ids = [64074, 64076, 64075, 63277, 64879, 64078]
idx = [int(np.where(S[:, 12] == i)[0][0]) for i in ids]
c0 = S[idx, :2].mean(0); h = np.sqrt(np.median(S[:, 8]))
print('%s: cluster centre %.5f %.5f (angle %.2f deg), spacing h %.5f' % (sys.argv[1].split('/')[-1], c0[0], c0[1], np.degrees(np.arctan2(c0[1]-C[1], c0[0]-C[0])), h))
print('   id        x          y       wall gap      vx         vy          W        V/h^2    rho      P')
for i, k in zip(ids, idx):
    s = S[k]; print('%6d %.7f %.7f %+.2e %+.3e %+.3e %+.4e %.3f %.4f %.4f' % (i, s[0], s[1], np.hypot(*(s[:2]-C))-Rc, s[2], s[3], s[9], s[8]/h**2, s[6]/s[8], 0.4*s[7]/s[8]))
near = np.where(np.hypot(S[:, 0]-c0[0], S[:, 1]-c0[1]) < hw+6*h)[0]
print('weights of the %d generators within %.3f of the cluster: min %.3e median %.3e max %.3e; the six: %s' % (len(near), hw+6*h, S[near, 9].min(), np.median(S[near, 9]), S[near, 9].max(), ' '.join('%.3e' % S[k, 9] for k in idx)))
# raster of the power diagram
ng = 700; xs = np.linspace(c0[0]-hw, c0[0]+hw, ng); ys = np.linspace(c0[1]-hw, c0[1]+hw, ng); X, Y = np.meshgrid(xs, ys)
best = np.full(X.shape, np.inf); own = np.full(X.shape, -1)
for k in near:
    p = (X-S[k, 0])**2+(Y-S[k, 1])**2-S[k, 9]
    m = p < best; best[m] = p[m]; own[m] = k
solid = np.hypot(X-C[0], Y-C[1]) < Rc
area = {k: np.sum((own == k) & ~solid)*(xs[1]-xs[0])*(ys[1]-ys[0]) for k in idx}
cen = {k: (X[(own == k) & ~solid].mean(), Y[(own == k) & ~solid].mean()) if area[k] > 0 else (np.nan, np.nan) for k in idx}
print('cells of the six in the raster: area/V and distance generator -> centroid of its cell (in h)')
for i, k in zip(ids, idx): print('  %6d area/V %.3f  centroid %.5f %.5f  generator-centroid distance %.2f h' % (i, area[k]/S[k, 8], cen[k][0], cen[k][1], np.hypot(cen[k][0]-S[k, 0], cen[k][1]-S[k, 1])/h))
img = np.zeros(X.shape); 
for q, k in enumerate(idx): img[own == k] = q+1
img[solid] = np.nan
fig, ax = plt.subplots(figsize=(7.5, 7.5))
ax.imshow(np.ma.masked_invalid(img), origin='lower', extent=[xs[0], xs[-1], ys[0], ys[-1]], cmap='tab10', vmin=0, vmax=9, interpolation='nearest')
edge = (own != np.roll(own, 1, 0)) | (own != np.roll(own, 1, 1)); ax.contour(X, Y, edge.astype(float), levels=[0.5], colors='k', linewidths=0.3)
ax.plot(S[near, 0], S[near, 1], 'k.', ms=3)
for q, (i, k) in enumerate(zip(ids, idx)):
    ax.plot(S[k, 0], S[k, 1], 'o', ms=5, mfc=plt.cm.tab10((q+1)/9), mec='w'); ax.plot(*cen[k], 'x', color='w', ms=7)
    ax.annotate(str(i), cen[k], color='w', fontsize=7)
th = np.linspace(0, 2*np.pi, 2000); ax.plot(C[0]+Rc*np.cos(th), C[1]+Rc*np.sin(th), 'r-', lw=1)
ax.set_xlim(xs[0], xs[-1]); ax.set_ylim(ys[0], ys[-1]); ax.set_aspect('equal'); ax.set_xlabel('x'); ax.set_ylabel('y')
ax.set_title('cells of the six wall generators (colours), generators (dots), cell centroids (x)\n%s' % sys.argv[1].split('/')[-1], fontsize=9)
fig.savefig(sys.argv[2], dpi=140, bbox_inches='tight'); print('wrote', sys.argv[2])
