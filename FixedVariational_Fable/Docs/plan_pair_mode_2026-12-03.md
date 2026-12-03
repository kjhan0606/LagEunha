# Stiff pair mode: local exact integration (option A) — plan, 2026-12-03

User decision 2026-12-03: "a안으로 먼저" (local exact integration of the stiff pair mode first).

## Facts (runs/JOBS.txt 2026-12-03 07:38 .. 08:40)

* KH Lecoanet d0, 256, t=2 (v169/v170): macro step 8.1e-5 with 8 ticks; the finest tick (1.0e-5) is set by the
  coupled weight-lever bound (`fraction.inc coupled_frequency`, omega 3.96e4) of ~0.1 % of the cells; through the
  reach rule ~7.6 % of the cells tick. Whole-mesh bounds: acoustic 9.1e-5 (cfl 0.2), AV 6.0e-5.
* `GFS_VAR_COUPLED_DIAG` (v171): the worst cell has one face with d/h = 0.0057, area 0.85 h, face centroid 1.12 h
  from the pair midpoint, lever L = |n/2 - c/d| = 197 (other faces 0.2 - 0.35).
* Coupled bound removed (`GFS_VAR_COUPLED_BOUND_FACTOR=1e6`): 2D Noh unchanged (bound never active, shock
  capturing unaffected); KH: one tick per step but weight heat per evaluation jumps 100-600x within 40
  evaluations (unstable pair modes; energy stays exact, kinetic energy goes to heat). cfl 0.4: same heating,
  13 rejected macro steps, 44 % slower.

## The mode

The reaction of a face f = (i, j) on its generators (kinetic_transpose.inc) is

    F_i = Phi_f l_f,   F_j = -Phi_f l_f',   l_f = n_f/2 - c_f/d_f  (lever vector),
    Phi_f = A_f (z_L + z_R) z_f,  z_f = (peff_i - peff_j)/(2 d_f)  (metric split).

For a near-coincident pair the lever |l_f| ~ (offset of the face centroid)/d >> 1 and points across the pair
axis: a relative velocity dv of the two generators along l_f sweeps the face (which sits ~h away, placed by the
weights) at rate A |l_f| dv. The unabsorbed part changes the two volumes, the pressures answer with Gamma = gamma
P/V, and Phi_f closes the loop: one oscillator per pair,

    q_f = l_f^ . (x_i - x_j),   mu_f q_f'' = -kappa_f q_f,
    kappa_f = (A_f |l_f| (1 - phi_f))^2 (Gamma_i + Gamma_j),   mu_f = m_i m_j/(m_i + m_j),

with phi_f the absorbed fraction of the one-sweep closure (fraction.inc header). Its frequency is the coupled
bound of the two cells. Everything else (the centre of mass of the pair, the motion along the pair axis, all
other faces) is slow.

## Algorithm (2D first; one rule for 1D/2D/3D)

1. Selection (no parameter): a face is a stiff pair when its own oscillator alone already puts the coupled
   bound of both cells below the acoustic bound of those cells. At most one per cell (a cell has at most one
   dominant pair, as for GFS_VAR_PAIR_BLOCK).
2. Split of the kick: for a stiff pair the force component along l_f^ of the pair face, linearised as
   -kappa_f q_f around the start of the tick, is taken out of the explicit kick; the rest of F stays explicit.
3. Exact sub-flow: in the drift of the tick, (q_f, p_f) of each stiff pair rotates exactly,
   q(h) = q cos(w h) + p/(mu w) sin(w h), p(h) = p cos(w h) - mu w q sin(w h), w^2 = kappa_f/mu_f; the
   pair's centre of mass and the transverse-free part drift as now. Independent per pair: no iteration.
4. Energy: the rotation conserves mu p^2/2 + kappa q^2/2 exactly; the difference between this quadratic form and
   the true (geometric) work of the pair face over the tick is the nonlinear remainder; it goes through the
   existing energy identity (U of the two cells), as the slip heat does now. Exact total energy is kept.
5. Bounds: a stiff pair's coupled frequency is removed from the step bound of its two cells; acoustic, AV and
   kinematic (d/|dv|, prevents crossing) bounds stay.
6. Switch `GFS_VAR_PAIR_EXACT=1` (test); default unchanged until the user adopts it.

## Tests

KH d0 256 t=2 -> 2.05 against the default: weight heat per evaluation at the default level (1.6e-4..2e-4,
no bursts), energy exact, wall time and steps; then 2D Noh, Sedov, Gresho, RT, KH 256 to t=4 (entropy and L2 vs
Lecoanet and Athena++ A256); then the same rule in 1D (suite.c) and 3D (src_amg).

## Open points

* kappa_f and l_f change along the tick (the lever is geometric); the linearisation is per tick, and step 4
  must absorb the change exactly — to be checked on the KH pairs (remainder vs. pair energy).
* Pairs that touch (two stiff faces sharing a cell) are excluded by the one-pair-per-cell rule; if they occur
  in numbers, a 3-body block is the extension.
