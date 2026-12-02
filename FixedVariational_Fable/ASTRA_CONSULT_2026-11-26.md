# Consultation request: dynamic-weight variational solver, 2026-11-26

Work tree: `/gpfs/kjhan/LagForce/FixedVariational_Fable_20261125_v1` (copies of the solver sources; the main tree
`/gpfs/kjhan/LagForce/Git_publish_native20pi_contact_20261104_v1` is untouched). Action log: `runs/JOBS.txt`.
Read-only review requested. No code change is asked from you.

## 1. Goal set by the user

One physics/algorithm for 1D, 2D, 3D and for every standard test (self-consistent, dimension-consistent, Occam, no
per-test patches, every change must be physically justified and necessary), 50-100 us per generator per step, and results
comparable to the dynamic Riemann solver (HLLC + Barth-Jespersen MUSCL on the same kind of moving Laguerre mesh, fixed
mass, `Exam/exam.c` av_mode 5). The user chose dynamic weights over fixed weights.

## 2. The scheme as it stands (2D file names; 1D `src1d/src`, 3D `src_amg` have the same pieces)

- Generators are the particles and move with their velocity. Cells are Laguerre cells; masses are fixed.
- Generator force (`src2d/lib2d/src/face_response.inc`, loop at ~l.150-200): each cell reconstructs a one-sided face
  pressure `P_i + dp_i` (Barth-Jespersen limited gradient). Force on i from a face:
  `-A (pbar - P_i) n + (A/d)(c - x_mid) J`, `pbar` = mean of the two one-sided face pressures, `J` their difference,
  `c` face centroid, `x_mid` pair midpoint. Energy closes for any one-sided `dp` through the covariant work
  `cov_work = A dp (g0 - n.v_i)`.
- Weight rates (`shared_graph.inc`, `shared_motion.inc`, `kinetic_transpose.inc`): `D^T M D (w - w_kin) = D^T A J`,
  `(D w)_f = (w_i - w_j)/(2d)`, `M_f = A (z_i + z_j)`, `z = rho c`. `w_kin` is the M-weighted fit of the face normal
  velocities to the reconstructed fluid velocity at the face centroid. Face slip `z_f = D(w - w_kin)` gives the
  impedance pressure `p'_f = (z_i+z_j) z_f`, heat `A (z_i+z_j) z_f^2`, and the reaction on the generators
  `-(A/d)(c - x_mid) p'_f` (+ gradient-coupling terms).
- Ownership bound (`contact.inc`, `three_site.h`, `clearance.h`): `s (W_i - W_j) <= G`, `G = d^2` for a face pair and
  `d_ij * d_nearest` for a non-neighbour "support cut"; stage-discrete active set with virtual-work force on the generators.
- Pair viscosity (`original_wall.inc`, `vp_cyl_pair_viscosity`, `vp_pair_q`): `delta = min(u, max(rec, f*u))`, `u` closing
  speed, `rec` = closing speed minus the jump predicted by a least-squares velocity gradient at the face centroid, `f` =
  compression/(compression + shape rate) with the balanced-strain shape rate; two-shock impedances with pair signal speed;
  heat split by impedance; the same acoustic term on opening faces. Explicit midpoint integrator, total energy exact.

## 3. What was found today (2D Gresho 128^2, t=0.6, restarts from t=0.3 unless noted)

Starting point (production "NABS2"): velocity L1 3.21 % vs Riemann 1.66 %, KE/KE0 0.98567 vs 0.99355.

Hypotheses tested and refuted (each by a run; details in `runs/JOBS.txt`):
conditional mass exchange on contact-induced face slip; removing the contact force on generators; removing `J` from the
generator force only (worse: its weight-reaction partner is left uncancelled); replacing `J` by `p'` (exact lever
cancellation; unstable); `J` weighted by the compression fraction (unstable / no gain); pressure-gradient limiter off;
compressive-only viscosity (`delta = f*u`: Gresho KE at the Riemann level but 2D Sedov fails or is poor);
Hugoniot-excess viscosity (two-shock minus acoustic pressure: 1D Shu-Osher stalls, 2D Sedov fails).

Measured facts:
- 87 % of the Gresho viscous heat came from the reconstruction-residual branch `rec`, 13 % from `f*u`; pairs closer
  than 0.5 h carry only 3 %.
- Every variant with the ownership bound keeps all generator pairs at >= 0.28 h in the shear zone; the Riemann run has
  pairs down to 0.09 h (468 cells below 0.3 h) and |W_i - W_j|/d^2 up to ~9.
- Acceleration noise in the shear zone (minus the exact centripetal field): variational 1.3-1.9 in every variant,
  Riemann 0.22, with pressure roughness only 1.3x.
- The least-squares velocity gradient used by the viscosity weights each face by A/d (A/d^2 in 3D) on the directional
  derivative dv/d, so a neighbour at d << h dominates and its velocity noise enters as dv/d.

## 4. The three changes now proposed (all behind environment switches; "KVF")

1. `GFS_VAR_OWNERSHIP_SCALE=kappa`: bound `s (W_i - W_j) <= kappa G` (`three_site.h`, `clearance.h`; 3D `three_site.h`,
   `support3d.h`). kappa = 9 and "no bound" (1e9) give identical runs in Gresho and 2D Sedov (max |dW|/d^2 5.4 and 4.5).
   The mesh builder (`ext/certified_native/native_geometry.c`) works unchanged with generators outside their cells.
2. `GFS_VAR_VOLUME_MATCH=1` (`shared_graph.inc`, 3D `native_graph.inc`): face impedance scaled by `d/h_pair`
   (`h = V^(1/D)`), i.e. `M_f = A (z_i+z_j) d/h`. The weight equation then reads
   `(Z/2h) sum_f A slip_f = pressure drive` (cell volume rate balanced) instead of `sum_f (A Z/2d) slip_f = ...`.
3. `GFS_VAR_AV_FIT=1` (`original_wall.inc` `vp_cyl_fit_velocity`; 3D `v3_shapes`): viscosity gradient fit weight `A*d`
   instead of `A/d` (2D) / `A/d^2` (3D) / `A` (1D).

Common idea: a face is weighted by A*d (the generator-face dual volume) so that a close pair cannot dominate.
The viscosity law itself is unchanged.

## 5. Results

2D Gresho, t=0.3 -> 0.6 restarts (L1 %, KE/KE0, velocity noise radial/tangential, acceleration noise):

| run | L1 % | KE/KE0 | noise vr / vt | acc noise |
|---|---|---|---|---|
| Riemann | 1.664 | 0.99355 | .0048 / .0073 | 0.22 |
| NABS2 (production) | 3.205 | 0.98567 | .0069 / .0167 | 1.79 |
| kappa=9 | 2.774 | 0.98999 | .0071 / .0141 | 0.29 |
| kappa=9 + volume match | 2.103 | 0.99159 | .0051 / .0112 | 0.22 |
| kappa=9 + fit | 2.159 | 0.99457 | .0071 / .0102 | 0.24 |
| kappa=9 + volume match + fit (KVF) | 1.234 | 0.99596 | .0028 / .0049 | 0.09 |
| volume match + fit, kappa=1 | 1.950 | 0.99011 | .0056 / .0083 | 1.23 |
| KVF, full run from t=0 | 1.180 | 0.99612 | .0028 / .0048 | 0.08 |

2D Sedov 128^2 glass, t=0.1:

| run | cells rho>4 | sector scatter | transverse speed | radial rho / P L1 | us/gen/step |
|---|---|---|---|---|---|
| Riemann | 128 | 1.11 % | .0164 | 3.27 / 1.95 % | - |
| NABS2 | 120 | 2.30 % | .0197 | 3.63 / 2.32 % | 27 |
| kappa=9 | 115 | 3.51 % | .0210 | 3.50 / 2.16 % | 28 |
| KVF (kappa=9 or no bound, identical) | 74 | 1.98 % | .0163 | 3.93 / 2.57 % | 25 |
| volume match + fit, kappa=1 | 68 | 1.66 % | .0155 | 4.00 / 2.60 % | 33 |

1D, 9 standard cases (`runs1d/A_VF.score`): volume match + fit leave every L1 unchanged to 3 digits except double
rarefaction (rho .0256 -> .0302, u .1628 -> .1535, p .0407 -> .0355). The ownership relaxation is not ported to 1D yet.

3D: with kappa=1 the 3D KH run passes t=0.94 at dt 2.9e-4 after a step-control fix (`LAG3D_SUPPORT_SAME_DT`: a trial
that fails while new support cuts are registered is repeated at the same dt), but 64^3 Noh reaches 22867 active contacts
and 400 s/step. 3D Sedov / KH / Noh with KVF are running (`runs/sedov3d_cd12_k9_vm_fit`, `kh3d_cd12_k9_vm_fit`,
`noh3d64_cd12_k9_vm_fit`); 3D Sedov KVF runs at 8.8 s/step (30 us/gen/step, no contact) against 20-30 s/step before.
The full KVF Gresho run costs 21 us/gen/step (production 38), max |dW|/d^2 4.74, no contact ever active, dE/E 1.8e-15.

## 6. Questions

1. Is the A*d (dual-volume) weighting the right principle for (a) the weight equation and (b) the viscosity gradient
   fit? Does `M_f = A Z d/h` break anything the original `M_f = A Z` guaranteed (acoustic-Riemann face velocity
   `u* = ubar + J/(z_i+z_j)`, impedance matching at density jumps, Galilean invariance, the energy identity, the CFL /
   Hessian bounds in `face_response.inc`)? Is there a more principled form of the same idea, e.g. solving the cell volume
   rates exactly (`D'^T A D w = volume flux of u*`) as the Riemann scheme does?
2. Ownership bound: keep (kappa=1) or remove? What does it protect that we have not tested? Known so far: without it
   and with a too-weak viscosity a 2D Sedov cell vanished (failure 4); with the reconstruction viscosity nothing fails
   in Gresho / 2D Sedov. Gresho prefers no bound, 2D Sedov sector scatter slightly prefers kappa=1 (1.66 vs 1.98 %),
   3D Noh is unaffordable with it.
3. 2D Sedov radial L1 gets 0.3-0.4 points worse with volume match + fit while the angular quality improves. Expected?
   Which of the two changes should do that, and is there a consistent remedy?
4. What have we missed? In particular any hidden physics behind (i) the noise being a kinematic consequence of pair
   exclusion, (ii) the reconstruction viscosity dissipating cell-scale jitter, (iii) the residual differences from the
   Riemann scheme (it fits weights to volumes evolved by per-face u*; we fit face velocities).
5. Which additional test would most likely falsify KVF?
