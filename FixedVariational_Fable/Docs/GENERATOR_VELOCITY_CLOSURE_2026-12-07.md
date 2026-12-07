# Generator velocity different from the cell velocity: the complete, energy-exact form (derivation only)

2026-12-07. Requested by the project lead after the half test `GFS_VAR_GEN_DRIFT` (generators drifted with
v + G (x - c) while every rate of the operator still assumed generators at v) made the wall toy worse.
No code was changed for this note. Symbols as in the manuscript (Section 3, Appendix B).

## 1. State, kinematics

Cell i: mass m_i, velocity v_i (momentum m_i v_i), thermal energy U_i, power weight W_i, generator x_i, volume V_i(x, W),
centroid c_i(x, W). Today the generator moves with the cell velocity, dx_i/dt = v_i. Here it moves with a separate
**site velocity** s_i,

    dx_i/dt = s_i .

A point x of the face f between i and j (n = (x_j - x_i)/d, d = |x_j - x_i|) has the normal speed (Appendix B with v -> s)

    w_f(x) = [ (x - x_i).s_i + (x_j - x).s_j ] / d + (Wdot_i - Wdot_j) / (2 d) .                       (1)

Volume and first moment of cell i follow from its faces:

    Vdot_i = sum_f  int_f w_f dA ,
    cdot_i = (1/V_i) sum_f int_f (x - c_i) w_f dA                                                      (2)

i.e. linear maps of (s, Wdot):

    Vdot = Q s + H Wdot ,           cdot = C s + D Wdot ,

    C_ii = (1/V_i) sum_f (1/d_f) int_f (x - c_i)(x - x_i)^T dA ,
    C_ij = (1/V_i)       (1/d_f) int_f (x - c_i)(x_j - x)^T dA ,
    D_ij Wdot = sum_f  A_f (c_f - c_i) / (2 d_f V_i) * (Wdot_i - Wdot_j) ,                             (3)

with c_f the face centroid. H is the Jacobian of equation (13) of the manuscript, Q the bisector volume rate.
Divergence theorem: C_ii + sum_j C_ij = 1 (identity matrix) for a cell without fixed faces. A regular hexagon has
C_ii = 0.556 x 1 (1/2 from the normal motion of its faces, 1/18 from their rotation), a 1D cell C_ii = 1/2, C_i,i+-1 = 1/4.
A fixed wall face has w = 0; a mirror face enters with s_j = R s_i (R = 1 - 2 n n^T), Wdot_j = Wdot_i.

## 2. Energy identity for ANY linear closure

Total energy E = sum (1/2) m v^2 + sum U. Reversible part of the thermal rate: Udot_i = -P_i Vdot_i. With

    f_k = sum_i P_i dV_i/dx_k     (the bare variational force, what the code computes today as -dU/dx at fixed W),
    l_k = sum_i P_i dV_i/dW_k     (the pressure-jump load of the weights),

    sum_i P_i Vdot_i = f.s + l.Wdot .

Let the closure be linear in the cell velocities plus a part that does not depend on them,

    s    = S v + s0 ,
    Wdot = B v + b0 .                                                                                  (4)

Then energy is conserved exactly, for any S, B, if the force on the momentum is

    F = S^T f + B^T l                                                                                   (5)

and the remaining power f.s0 + l.b0 is booked as heat (it is what the present scheme books for the pressure-jump part
b0 = B_S l, where l.B_S l >= 0). Today S = 1, s0 = 0, B = B_K T (kinematic trace and its m-sweep inverse), and (5) is
"variational force + kinetic_trace_transpose". Nothing else changes in the bookkeeping.

- Momentum: sum F = 0 if a uniform velocity u gives s = u and Wdot = 0 (S 1 = 1, B 1 = 0); then sum_k (S^T f)_k = sum f = 0.
- Angular momentum: if a rigid rotation of the cell velocities gives the rigid rotation of the sites and Wdot = 0.
- Why the half test failed: it used s = v + G (x - c) but F = f and Wdot = B_K T v: (5) was violated in both terms; the
  faces were moved by generators that the weight rates did not know about.

## 3. Closures

### (A) present: s = v, weights fitted so that faces follow the fluid
Wdot^kin = argmin sum_f M_f [ w_f(c_f; v, Wdot) - u_f ]^2 (u_f = reconstructed fluid speed at the face).
Nothing ties cdot_i to v_i: measured cdot - v = 0.007 / 0.29 / 4.4-6.6 sqrt(V) per unit time (upstream / side /
stagnation zone of the Re 20 cylinder); on jittered 2D lattices 45 % of the face-speed mismatch remains even with the
exact solve (1D-like lattices: 0).

### (B) centroid condition as a hard constraint (the "complete form" of the reviewer's option d)
Require cdot_i = v_i for every cell:

    C s + D Wdot = v ,      Wdot = B_K (T_u v - T_x s) + b0                                           (6)

(T_u v = fluid speeds at the faces, T_x s = face speeds caused by the sites), i.e.

    (C - D B_K T_x) s = (1 - D B_K T_u) v - D b0 .                                                     (7)

A D N x D N sparse system with 2x2 (3x3) blocks on the face-neighbour graph. Properties:
- C alone is diagonally dominant (0.5-0.56 on the diagonal, the rest spread over the neighbours with total 1 - C_ii), so
  damped Jacobi sweeps converge for (C s = rhs); the product D B_K T_x needs the weight sweeps inside each sweep.
- **Degenerate where the weights can follow the fluid exactly.** In 1D (and on any lattice that is 1D-like) the weight
  rates make every face move with the fluid whatever the sites do: (1) with Wdot solved for w_f = u_f gives
  cdot_i = (u_left + u_right)/2 independent of s. Then C - D B_K T_x = 0: site positions are pure gauge and (7) has no
  solution structure (0 s = small). So (B) cannot be "one rule for 1D, 2D, 3D" as a hard constraint.
- The term D b0 makes the sites move in response to pressure jumps (s0 != 0); its power f.s0 has no sign.
- It does not control the offset x_i - c_i: d/dt (x_i - c_i) = s_i - v_i is whatever (7) needs.
=> (B) is rejected as stated.

### (C) centroidal closure: the generator rides its own centroid, the weights do the fitting
Constraint (exact, per cell):      s_i = cdot_i(s, Wdot)          <=>   (1 - C) s = D Wdot .           (8)
The offset x_i - c_i is then constant in time: a mesh that starts centroidal (x = c) stays centroidal, and "particle =
generator = centre of mass of the cell" holds as a geometric statement, not only as a label.
Weights (N unknowns) by least squares, one functional for every dimension:

    J(Wdot) = sum_f M_f [ w_f - u_f ]^2  +  sum_i m_i | cdot_i - v_i |^2 * (1/tau^2 weight, see below)   (9)

with s eliminated through (8). Both terms vanish for uniform translation and rigid rotation; in 1D the first term can be
made zero and the second is then O(h^2) automatically, so (C) reduces to the present 1D scheme with x = c (no gauge
problem: (8) fixes the sites). In 2D/3D the second term is what is missing today: the 45 % that the face fit cannot
remove is distributed so that the cells do not walk away from their momentum.
- Relative weight of the two terms: both are (speed)^2 x (measure). With M_f = A_f d_f / l_f (present metric) the natural
  companion is V_i / h_i^2 ... x h_i^2 = V_i, i.e. sum_i V_i |cdot_i - v_i|^2 / ... -> one dimensionless factor of order
  one remains (to be fixed by the toy, not per test). This is the one constant of (C).
- Solve: (8) is a Jacobi-friendly system for s given Wdot ((1 - C) has 0.44-0.5 on the diagonal and the same off-diagonal
  mass with opposite sign: singular for uniform translation, as it must be - a uniform shift of all sites is fixed by
  sum m s = sum m v). The normal equations of (9) are solved by the same damped-Jacobi sweeps as today (local closure).
- Energy: (C) is a linear closure (4) with s0 = 0 for the kinematic part; F = S^T f + B^T l by (5); the transposes are the
  adjoint sweeps (the forward sweeps with the transposed blocks), as kinetic_trace_transpose is today.
- Walls: a mirror face contributes to C and D with the image (s_j = R s_i); a fixed solid facet has w = 0. The wall cell's
  site then cannot run into the wall: its centroid cannot, and it rides the centroid. (Needs the wall as mirror faces or
  the wall fit of build v248 for u_f.)
- Close pairs: with x = c for disjoint convex cells of volume V, two sites closer than eps h need cells thinner than
  eps h, i.e. an aspect ratio 1/eps: sticking requires real slivers, which the face term resists.

### (D) cheaper variant of (C): keep s = v, change only the fit
Same J as (9) but with s = v (no constraint (8)). Generators stay the particles in the old sense; the centroid term pulls the
cells back onto their momentum, but the offset is not frozen (d/dt (x - c) = v - cdot, small where J is small).
Implementation = one extra block of rows in the present least-squares operator and its transpose; no site solve.
It is the natural first step: if (D) already keeps |cdot - v| small in the toy and at the stagnation point, (C) is not
needed; if the residual stays large, (C) adds (8).

## 4. Cost (estimate, 2D)
- (D): face integrals for D (already available as face points), one more matrix-free block per sweep: +10-20 % of the
  weight closure.
- (C): additionally the blocks C_ii, C_ij per face (three face points each), a site solve of ~8 sweeps of 2x2 blocks
  inside the evaluation and its adjoint: roughly doubles the closure (the closure is ~30 % of an evaluation today).
Both stay local (fixed number of sweeps), parallel per cell / per face with the existing incidence gathers.

## 5. What to test, in this order
1. (D) on the toys (runs/toy_collide): jittered lattice Mach 0.3 / 2: |cdot - v| and the face residual against the factor
   in (9); wall toy against real mirror particles; 1D-like lattice must reproduce the present result.
2. (D) on the Re 20 cylinder from t = 0 without merging (the stagnation zone measurements of this note as the yardstick).
3. Only if needed: (C). Then the standard tests (Gresho and Kelvin-Helmholtz first: the centroid term must not add noise
   to a sheared mesh), and the 1D / 3D ports.

## 6. Open points
- The dimensionless factor in (9).
- (C) changes "generator moves with the cell velocity" to "generator moves with its centroid, whose velocity is fitted to
  the cell velocity": a decision of the project lead.
- The pressure-jump part b0 moves centroids too (D b0); in (C) the sites follow it through (8) with s0 = (1 - C)^-1 D b0;
  its power f.s0 has to be booked with the slip heat (sign to be checked numerically).

## 7. Test of (D) and a correction of (C) (same day)

(D) was implemented as `GFS_VAR_CENTROID_FIT=lambda` (build v251, default off; shared_graph.inc, fraction.inc; the power
identity closes, dE = 0 on the toy). Jittered lattice, Mach 0.3 ramp, FIRST evaluation (identical state in every run),
rms |cdot - v| in sqrt(V) per unit time and rms face residual (face speed - fluid speed):

| closure | sweeps | rms cdot - v | face residual |
|---|---|---|---|
| generators only (no weight rates) | - | 0.994 | 5.66e-3 |
| present fit (lambda = 0) | 8 / 64 | 0.824 / 0.801 | 2.46e-3 / 1.94e-3 |
| lambda = 1 | 8 / 64 | 0.762 / 0.696 | 3.56e-3 / 4.42e-3 |
| lambda = 10 | 8 / 64 | 0.724 / 0.553 | 5.29e-3 / 1.27e-2 |
| lambda = 100 | 8 | 0.718 | 5.66e-3 |

The centroid mismatch falls by at most a third while the face fit is destroyed (at lambda = 10 with 64 sweeps the faces
follow the fluid worse than with no weight rates at all). One scalar per cell cannot control the two components of the
centroid velocity: N unknowns against D N conditions, as the reviewer said. **(D) does not do the job.**

**Correction of (C).** With the constraint s = cdot the sites obey (1 - C) s = D Wdot, and (1 - C) is singular only for a
uniform translation: the site velocities are then a function of the N weight rates alone. The motion is confined to an
N-parameter family and cannot follow a general velocity field (with Wdot = 0 nothing moves). (C) as written in section 3
is ill-posed; the sentence "reduces to the present 1D scheme" holds only in 1D. It is withdrawn.

What remains of this line: the D N site velocities are the only unknowns that can satisfy the D N centroid conditions.
A well-posed form in every dimension is the LEAST-NORM correction
    minimise sum_i m_i |s_i - v_i|^2   subject to   C s + D Wdot(s, v) = v ,
which gives s = v where the weights already make the centroid follow (1D, 1D-like lattices: the constraint is empty) and a
unique correction elsewhere. On the toy its size would be of the order of the measured mismatch, 0.7-0.8 sqrt(V) per unit
time (C_ii ~ 0.56), i.e. comparable to the velocity difference across a cell: the generators would no longer be
Lagrangian markers of the fluid to that order. Not implemented.

## 8. Site correction implemented and measured (same day): ill-conditioned

`GFS_VAR_SITE_NORM=1` (build v252, default off): s = v + delta, delta = -J e with J = Jacobi sweeps of C delta = -e, weights
follow the sites (da = B_K tau(delta)), closed bookkeeping (extra volume rate in Vdot, reaction force
-[(C-1)^T + T^T B_K D^T] J^T y). The power identity closes at the first evaluation (defect 1e-16).
Jittered lattice toy, first evaluation, rms e = |cdot - v| = 0.824 sqrt(V) per unit time:

| sweeps (damping) | residual of the centroid condition | rms |delta| / sqrt(V) |
|---|---|---|
| 2 (0.5) | 0.66 | 1.2 |
| 12 (0.5) | 0.42 | 5.1 |
| 12 (1) | 0.30 | 8.4 |
| 40 (0.5) | 0.22 | 11.3 |
| 100 (0.3) | 0.15 | 13.9 |

The site velocities needed are 10-17 times the mismatch they remove and they are cell-scale noise: C has eigenvalues
near C_ii - (1 - C_ii) ~ 0.1 for site motions that alternate from cell to cell (a site and its neighbours moving in
opposite directions hardly move the centroids), and the centroid mismatch of an irregular mesh is mostly of that kind.
A run with 12 sweeps fails in the first step (operator failure 12). Enforcing "centroid follows the momentum" through the
site velocities is therefore not usable: the generators would be scrambled at many times the fluid velocity differences.
With section 7 this closes the line: neither the weights (too few unknowns) nor the sites (ill-conditioned) can tie the
cell centroid to the cell momentum in 2D with one power weight per cell.
